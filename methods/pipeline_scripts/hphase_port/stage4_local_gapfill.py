#!/usr/bin/env python3
"""Stage 04 v4: High-recall Hphase/Rye multi-tier local gap closure & gapless terminal bridging
with common-coordinate projection POA, direct flank dovetail rescue, 4-source contig bridging,
and mosdepth 1kb-window HiFi depth verification."""
import argparse
import itertools
import re
import subprocess
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

from rye_stage_io import Bed, Fasta, Paf, assembly_chromosomes, read_paf, read_table, reverse_complement
from rye_stage_io import write_fasta, write_table

CIGAR = re.compile(r"(\d+)([MIDN=X])")
N_RUN = re.compile(r"N+")
LEFT_TELO = re.compile(r"(?:CCCTAAA){10,}")
RIGHT_TELO = re.compile(r"(?:TTTAGGG){10,}")


def flip_strand(strand):
    return "-" if strand == "+" else "+"


def is_low_complexity(seq, k=6, max_top3_frac=0.45):
    """Guard against collapsing pure simple-satellite tracts such as (GAA)n / (TTC)n."""
    if len(seq) < 300:
        return False
    sample = seq if len(seq) <= 12000 else (seq[:6000] + seq[-6000:])
    total = len(sample) - k + 1
    if total <= 0:
        return False
    counts = Counter(sample[i:i + k] for i in range(total))
    top3 = sum(v for _, v in counts.most_common(3))
    return (top3 / total) >= max_top3_frac


def trim_preserves_sunk(sunk, fasta, seq_name, a, b, lt, rt, patch):
    """Ensure trimming [a-lt, a] and [b, b+rt] never deletes genome-wide unique SUNk sequence
    unless that sequence is preserved inside `patch`."""
    if sunk is None or patch is None:
        return True
    patch_kmers = None
    for side_seq, trim_len, s_lo, s_hi in (
        ("L", lt, max(0, a - lt), a),
        ("R", rt, b, min(fasta.records[seq_name][0], b + rt)),
    ):
        if trim_len <= 500:
            continue
        sunk_bp = sunk.overlap(seq_name, s_lo, s_hi)
        if sunk_bp <= max(1200, int(0.15 * trim_len)):
            continue
        # Trimmed interval contains substantial genome-wide unique sequence; verify `patch` retains it (k=15 tolerates ~3-5% ONT error)
        if not patch or len(patch) < 15:
            return False
        if patch_kmers is None:
            patch_kmers = {patch[i:i + 15] for i in range(0, len(patch) - 14)}
        trimmed_seq = fasta.fetch(seq_name, s_lo, s_hi)
        step = max(1, (len(trimmed_seq) - 15) // 400)
        probes = [trimmed_seq[i:i + 15] for i in range(0, max(1, len(trimmed_seq) - 14), step)]
        kept = sum(1 for km in probes if km in patch_kmers)
        if probes and (kept / len(probes)) < 0.25:
            return False
    return True


def n_runs(fasta, name):
    offset, pending = 0, None
    for chunk in fasta.chunks(name):
        for hit in (N_RUN.finditer(chunk) if "N" in chunk else ()):
            start, end = offset + hit.start(), offset + hit.end()
            if pending and pending[1] != start:
                yield pending
                pending = None
            pending = (pending[0] if pending else start, end)
            if hit.end() < len(chunk):
                yield pending
                pending = None
        if pending and pending[1] < offset + len(chunk):
            yield pending
            pending = None
        offset += len(chunk)
    if pending:
        yield pending


def gap_intervals(fasta):
    return {name: [(a, b) for a, b in n_runs(fasta, name)
                   if a > 0 and b < fasta.records[name][0]]
            for name in assembly_chromosomes(fasta).values()}


def terminal_telomere_caps(fasta, scan_bp=5_000):
    caps = {}
    for name, (size, *_) in fasta.records.items():
        w = min(scan_bp, size)
        caps[name, "left"] = bool(LEFT_TELO.search(fasta.fetch(name, 0, w)))
        caps[name, "right"] = bool(RIGHT_TELO.search(fasta.fetch(name, size - w, size)))
    return caps


def projection(hit, cut, right):
    """Map a reference cut to oriented query, handling cuts inside deletions across 100N gaps."""
    ops = CIGAR.findall(hit.tags.get("cg", ""))
    if not ops:
        return None
    q, _ = hit.oriented_query("+")
    t = hit.start
    options = []
    for length, op in ops:
        length = int(length)
        if op in "M=X":
            if t <= cut <= t + length:
                options.append(q + cut - t)
            q += length
            t += length
        elif op == "I":
            if t == cut:
                options.extend((q, q + length))
            q += length
        elif op in "DN":
            if t <= cut <= t + length:
                options.append(q)
            t += length
        if t > cut:
            break
    return (max(options) if right else min(options)) if options else None


def supported_anchor(hit, lo, hi, sunk, minimum):
    reference, bp = hit.start, 0
    for length, op in CIGAR.findall(hit.tags.get("cg", "")):
        length = int(length)
        if op in "M=X" and op != "X":
            bp += sunk.overlap(hit.target, max(lo, reference), min(hi, reference + length))
        if op in "M=XDN":
            reference += length
    return bp >= minimum


def collect_terminal_links(mappings, technology, name, fasta, chrom_set, unplaced, caps, args):
    """Extract canonical single-molecule terminal bridges on one long read (with 12kb flank pad)."""
    term_hits = []
    for hit in mappings:
        if (hit.target not in fasta.records or hit.mapq < args.term_mapq
                or hit.identity < args.identity or hit.tags.get("tp", "P") == "S"):
            continue
        tlen = fasta.records[hit.target][0]
        if tlen != hit.tlen:
            raise ValueError(f"PAF target length disagrees with FASTA on {hit.target}")
        min_req = min(args.term_min_span, max(args.min_flank, int(0.6 * tlen)))
        if hit.end - hit.start >= min_req:
            term_hits.append(hit)
    if len(term_hits) < 2:
        return {}

    term_hits.sort(key=lambda h: (h.qstart, h.qend))
    found = {}
    for idx in range(len(term_hits) - 1):
        h1, h2 = term_hits[idx], term_hits[idx + 1]
        t1, t2 = h1.target, h2.target
        if t1 == t2 or (t1 in chrom_set and t2 in chrom_set):
            continue
        if t1 not in unplaced and t2 not in unplaced:
            continue
        l1, l2 = fasta.records[t1][0], fasta.records[t2][0]
        st1, st2 = h1.strand, h2.strand
        end1 = "right" if st1 == "+" else "left"
        end2 = "left" if st2 == "+" else "right"
        if caps[t1, end1] or caps[t2, end2]:
            continue
        ovh1 = (l1 - h1.end) if st1 == "+" else h1.start
        ovh2 = h2.start if st2 == "+" else (l2 - h2.end)
        if ovh1 > args.term_max_overhang or ovh2 > args.term_max_overhang:
            continue
        q_delta = h2.qstart - h1.qend
        if q_delta < -args.term_max_overlap or q_delta > args.max_patch:
            continue
        # Pad 15kb into both aligned flanks on the read so resolve_junction can anchor POA even when ovh > 0
        qstart = max(h1.qstart, min(h1.qend, h2.qstart) - 15_000)
        qend = min(h2.qend, max(h1.qend, h2.qstart) + 15_000)

        forward = (t1, st1, t2, st2, "+", ovh1, ovh2)
        reverse = (t2, flip_strand(st2), t1, flip_strand(st1), "-", ovh2, ovh1)
        if t1 in chrom_set:
            chosen = forward if st1 == "+" else reverse
        elif t2 in chrom_set:
            chosen = forward if st2 == "+" else reverse
        else:
            chosen = min(forward, reverse)
        a_seq, a_st, b_seq, b_st, r_str, ovh_l, ovh_r = chosen
        key = (a_seq, a_st, b_seq, b_st)
        found[key] = (technology, name, qstart, qend, r_str, q_delta, ovh_l, ovh_r)
    return found


def pick_dominant_side(cands):
    """Select unambiguous best side anchor: (span, mapq, q, pad, oq_start, oq_end)."""
    if not cands:
        return None
    ordered = sorted(cands, key=lambda x: (x[0], x[1]), reverse=True)
    if len(ordered) == 1:
        return ordered[0]
    top, second = ordered[0], ordered[1]
    # If two projections agree closely on q (within 800bp), or top span dominates >=1.8x
    if abs(top[2] - second[2]) <= 800 or top[0] >= 1.8 * second[0]:
        return top
    return None


def collect_split(mappings, tech, gaps, ends, sunk, args):
    max_tip = 75_000
    outer_pad = 18_000
    anchors = defaultdict(lambda: [list(), list()])
    ont = tech.startswith("ONT")
    window_only_mapq = (tech == "ONT_ALL")
    for h in mappings:
        if h.target not in gaps or h.identity < args.identity or h.tags.get("tp") == "S":
            continue
        for a, b in itertools.islice(gaps[h.target], bisect_right(ends[h.target], h.start - (max_tip + 1)), None):
            if a > h.end + max_tip:
                break
            for side, cut in enumerate((a, b)):
                lo, hi = (max(h.start, a - args.flank), min(a, h.end)) if side == 0 else (max(b, h.start), min(h.end, b + args.flank))
                span = hi - lo
                min_span = (8_000 if ont else 4_500) if (h.mapq >= 20 and not window_only_mapq) else ((12_000 if ont else 7_000) if h.mapq >= 5 else (20_000 if ont else 10_000))
                if span < min_span:
                    continue
                edge = min(h.end, max(cut, h.start))
                tip_dist = abs(cut - edge)
                if tip_dist > max_tip:
                    continue
                # Never allow an alignment that stops short of the gap to skip over genome-wide unique SUNk sequence
                if tip_dist > 500:
                    t_lo, t_hi = (edge, cut) if edge < cut else (cut, edge)
                    if sunk.overlap(h.target, t_lo, t_hi) > max(1200, int(0.15 * tip_dist)):
                        continue
                if window_only_mapq:
                    # ONT_ALL MAPQ is relative to gap_windows.fa only; require genome-wide SUNk anchor unless tip is duplicated (MAPQ=0 overlap)
                    if not supported_anchor(h, lo, hi, sunk, args.anchor_bp) and not (span >= 30_000 and h.identity >= 0.94):
                        continue
                elif h.mapq < 10:
                    high_id = h.identity >= (0.945 if ont else 0.990) and span >= (35_000 if ont else 15_000)
                    if not high_id and not supported_anchor(h, lo, hi, sunk, max(args.anchor_bp, 1000)):
                        continue
                elif not (span >= 20_000 or (h.mapq >= 20 and span >= 10_000)) and not supported_anchor(h, lo, hi, sunk, args.anchor_bp):
                    continue
                q = projection(h, edge, bool(side))
                outer = min(h.end, max(b, edge) + outer_pad) if side else max(h.start, min(a, edge) - outer_pad)
                pad = projection(h, outer, bool(side))
                if q is None or pad is None:
                    continue
                q_est = q + (cut - edge)
                if 0 <= q_est <= h.qlen and 0 <= pad <= h.qlen:
                    oq_s, oq_e = h.oriented_query("+")
                    # Restrict oriented query extent to the side of the gap when h is a continuous read spanning gs..ge
                    if side == 0 and h.end > a:
                        oq_e = q
                    elif side == 1 and h.start < b:
                        oq_s = q
                    anchors[h.target, a, b, h.strand, h.qlen][side].append((span, h.mapq, q_est, pad, oq_s, oq_e))
    result = []
    for (name, a, b, st, length), (left_cands, right_cands) in anchors.items():
        best_l = pick_dominant_side(left_cands)
        best_r = pick_dominant_side(right_cands)
        if best_l is None or best_r is None:
            continue
        _, _, l, la, l_oqs, l_oqe = best_l
        _, _, r, ra, r_oqs, r_oqe = best_r
        # Prevent false self-overlapping satellite decoy hits where L and R map to the same segment of the read
        if r_oqe <= l_oqe + 1500 or l_oqs >= r_oqs - 1500:
            continue
        delta = r - l
        if not -75_000 <= delta <= args.max_patch:
            continue
        x, y = min(la, ra, l, r), max(la, ra, l, r)
        if st == "-":
            x, y = length - y, length - x
        result.append(((name, a, b), (tech, mappings[0].query, x, y, st, delta, l - min(la, ra, l, r), r - min(la, ra, l, r))))
    return result


def unique_molecules(rows):
    result = {}
    for row in rows:
        tech, name = row[:2]
        key = ("ONT" if tech.startswith("ONT") else tech, name)
        if key not in result or tech == "ONT":
            result[key] = row
    return result


def iter_relevant_paf_groups(paf_path, gaps, ends, chr_lens, unplaced, use_term, margin):
    """Stream PAF grouped by query name, parsing CIGAR tags ONLY for reads near gaps, chromosome ends, or unplaced contigs."""
    def group_relevant(lines):
        for line in lines:
            f = line.split("\t", 9)
            if len(f) < 9:
                continue
            tname = f[5]
            if use_term and tname in unplaced:
                return True
            if tname in gaps:
                ts, te = int(f[7]), int(f[8])
                if use_term and (ts <= margin or te >= chr_lens[tname] - margin):
                    return True
                glist = gaps[tname]
                idx = bisect_right(ends[tname], ts - (margin + 1))
                if idx < len(glist) and glist[idx][0] <= te + margin:
                    return True
        return False

    def parse_lines(lines):
        out = []
        for row in lines:
            f = row.rstrip("\n").split("\t")
            out.append(Paf(f[0], *map(int, f[1:4]), f[4], f[5], *map(int, f[6:12]),
                           {tag[:2]: tag[5:] for tag in f[12:]}))
        return out

    cur_q = None
    buf = []
    with open(paf_path) as handle:
        for line in handle:
            if not line.strip():
                continue
            tab = line.find("\t")
            if tab < 0:
                continue
            q = line[:tab]
            if q != cur_q:
                if buf and group_relevant(buf):
                    yield cur_q, parse_lines(buf)
                cur_q = q
                buf = [line]
            else:
                buf.append(line)
        if buf and group_relevant(buf):
            yield cur_q, parse_lines(buf)


def collect(args):
    fasta = Fasta(args.fasta)
    sunk = Bed(args.sunk)
    gaps = gap_intervals(fasta)
    ends = {seq: [gap[1] for gap in positions] for seq, positions in gaps.items()}
    chr_lens = fasta.lengths()
    chrom_set = set(assembly_chromosomes(fasta).values())
    unplaced = set(fasta.records) - chrom_set
    use_term = bool(args.terminal_evidence and unplaced)
    caps = terminal_telomere_caps(fasta) if use_term else {}
    margin = max(85_000, args.term_max_overhang + 10_000)

    candidates = defaultdict(list)
    term_candidates = defaultdict(list)
    for technology, paf in args.paf:
        for name, mappings in iter_relevant_paf_groups(paf, gaps, ends, chr_lens, unplaced, use_term, margin):
            anchors = defaultdict(lambda: (set(), set()))
            if args.split_reads:
                for h in mappings:
                    if h.target not in fasta.records or fasta.records[h.target][0] != h.tlen:
                        raise ValueError(f"PAF target differs from scaffold FASTA: {h.target}")
                for key, rec in collect_split(mappings, technology, gaps, ends, sunk, args):
                    candidates[key].append(rec)
            for hit in (() if args.split_reads else mappings):
                if (hit.target not in gaps or hit.mapq < args.mapq or hit.identity < args.identity
                        or hit.tags.get("tp", "P") == "S"):
                    continue
                if fasta.records[hit.target][0] != hit.tlen:
                    raise ValueError(f"PAF target length disagrees with FASTA on {hit.target}")
                i = bisect_right(ends[hit.target], hit.start - args.flank)
                for start, stop in itertools.islice(gaps[hit.target], i, None):
                    if start > hit.end + args.flank:
                        break
                    left_start, left_stop = max(0, start - args.flank, hit.start), min(start, hit.end)
                    right_start, right_stop = max(stop, hit.start), min(stop + args.flank, hit.end)
                    sides = anchors[hit.target, start, stop, hit.strand, hit.qlen]
                    for side, (lo, hi, cut) in enumerate(((left_start, left_stop, start),
                                                          (right_start, right_stop, stop))):
                        if hi - lo < args.min_flank or not supported_anchor(hit, lo, hi, sunk, args.anchor_bp):
                            continue
                        pos = projection(hit, cut, right=bool(side))
                        if pos is not None:
                            sides[side].add(pos)
            per_gap = defaultdict(set)
            for (chrom, a, b, strand, qlen), (left, right) in anchors.items():
                if len(left) != 1 or len(right) != 1:
                    continue
                qstart, qend = next(iter(left)), next(iter(right))
                if 0 <= qstart <= qend <= qlen and qend - qstart <= args.max_patch:
                    if strand == "-":
                        qstart, qend = qlen - qend, qlen - qstart
                    per_gap[chrom, a, b].add((qstart, qend, strand))
            if len(per_gap) == 1:
                for key, projections in per_gap.items():
                    if len(projections) == 1:
                        candidates[key].append((technology, name, *next(iter(projections))))

            if use_term:
                t_links = collect_terminal_links(mappings, technology, name, fasta, chrom_set, unplaced, caps, args)
                if t_links:
                    for t_key, rec in t_links.items():
                        term_candidates[t_key].append(rec)

    needed = defaultdict(set)
    rows = []
    for key, reads in sorted(candidates.items()):
        unique = unique_molecules(reads)
        if len(unique) < args.min_reads:
            continue
        for row in unique.values():
            rows.append((*key, *row))
            needed[row[0]].add(row[1])
    fields = ("seq", "gap_start", "gap_end", "tech", "read", "qstart", "qend", "strand")
    if args.split_reads:
        fields += ("q_delta", "left_cut", "right_cut")
    write_table(args.evidence, fields, rows)

    if args.terminal_evidence:
        t_rows = []
        for key, reads in sorted(term_candidates.items()):
            unique = unique_molecules(reads)
            if not args.split_reads and len(unique) < args.min_reads:
                continue
            med_net = median(r[5] - r[6] - r[7] for r in unique.values())
            kept = [r for r in unique.values()
                    if abs((r[5] - r[6] - r[7]) - med_net) <= max(2_500, abs(med_net) * 0.25)]
            if len(kept) < (1 if args.split_reads else args.min_reads):
                continue
            for r in kept:
                t_rows.append((*key, *r))
                if -60_000 <= r[5] <= args.max_patch:
                    needed[r[0]].add(r[1])
        write_table(args.terminal_evidence,
                    ("left_seq", "left_strand", "right_seq", "right_strand",
                     "tech", "read", "qstart", "qend", "read_strand", "q_delta", "ovh_left", "ovh_right"),
                    t_rows)

    for tech, _ in args.paf:
        Path(f"{args.evidence}.{tech}.ids").write_text("".join(f"{name}\n" for name in sorted(needed[tech])))


def selected_segments(reads, rows, key_fn):
    requests = defaultdict(list)
    for row in rows:
        requests[row["read"]].append(row)
    parts = defaultdict(list)
    if not requests or not Path(reads).is_file() or Path(reads).stat().st_size == 0:
        return parts
    with open(reads) as handle:
        while header := handle.readline():
            sequence = handle.readline().strip().upper()
            plus, qual = handle.readline(), handle.readline()
            if not header.startswith("@") or not plus.startswith("+") or len(sequence) != len(qual.strip()):
                raise ValueError(f"Invalid four-line FASTQ: {reads}, {header.rstrip()}")
            read = header[1:].split()[0]
            for row in requests.pop(read, []):
                a, b = int(row["qstart"]), int(row["qend"])
                if not 0 <= a <= b <= len(sequence):
                    raise ValueError(f"PAF offsets exceed the FASTQ length for {read}")
                patch = sequence[a:b]
                st_col = row.get("strand") or row.get("read_strand")
                if st_col == "-":
                    patch = reverse_complement(patch)
                if re.fullmatch(r"[ACGT]*", patch):
                    parts[key_fn(row)].append((row["tech"], read, patch))
    if requests:
        raise ValueError(f"{reads}: {len(requests)} selected read IDs were not found")
    return parts


def consensus(parts, abpoa, folder, min_reads, force_poa=False, len_tol=0.15):
    support = Counter(patch for _, _, patch in parts)
    top = support.most_common(2)
    if not top:
        return None, "no_supported_bridge", 0
    unique_reads = len({(tech, read) for tech, read, _ in parts})
    if "" in support and support[""] >= min_reads and support[""] >= unique_reads / 2:
        return "", "exact_zero_bp_consensus", support[""]
    if not force_poa and top[0][1] >= min_reads and top[0][1] > unique_reads / 2:
        return top[0][0], "exact_read_consensus", top[0][1]
    non_empty = [(t, r, p) for t, r, p in parts if p]
    unique_ne = len({(t, r) for t, r, _ in non_empty})
    if not abpoa or unique_ne < (min_reads if force_poa else 3):
        return None, "conflicting_or_low_support", unique_reads
    typical = median(len(patch) for _, _, patch in non_empty)
    if typical > (160_000 if force_poa else 60_000):
        return None, "consensus_span_exceeds_local_limit", unique_ne
    tmp = Path(folder) / "candidate_patches.fa"
    with tmp.open("w") as handle:
        for index, (_, _, patch) in enumerate(non_empty):
            write_fasta(handle, f"read_{index}", (patch,))
    result = Path(folder) / "consensus.fa"
    try:
        with result.open("w") as handle:
            subprocess.run([abpoa, "-m", "0", "-r", "0", str(tmp)], stdout=handle, stderr=subprocess.DEVNULL, check=True, timeout=45)
    except (subprocess.TimeoutExpired, subprocess.CalledProcessError):
        return None, "poa_timeout_or_error", unique_ne
    if result.stat().st_size == 0:
        return None, "poa_empty_output", unique_ne
    fasta = Fasta(result)
    patch = fasta.fetch(next(iter(fasta.records)))
    if not re.fullmatch(r"[ACGT]+", patch) or abs(len(patch) - typical) > max(150, typical * len_tol):
        return None, "poa_consensus_failed_checks", unique_ne
    return patch, "local_poa_consensus", unique_ne


def select_terminal_chains(fasta, term_rows, min_reads, max_chain=5, dominance_ratio=3.0):
    chrom_map = assembly_chromosomes(fasta)
    chrom_seqs = set(chrom_map.values())
    unplaced = set(fasta.records) - chrom_seqs
    caps = terminal_telomere_caps(fasta)

    out_edges = defaultdict(lambda: defaultdict(list))
    in_edges = defaultdict(lambda: defaultdict(list))
    for r in term_rows:
        a, sa, b, sb = r["left_seq"], r["left_strand"], r["right_seq"], r["right_strand"]
        out_edges[a, sa][b, sb].append(r)
        in_edges[b, sb][a, sa].append(r)
        if a in unplaced and b in unplaced:
            rev = dict(r)
            rev["left_seq"], rev["left_strand"] = b, flip_strand(sb)
            rev["right_seq"], rev["right_strand"] = a, flip_strand(sa)
            rev["read_strand"] = flip_strand(r["read_strand"])
            rev["ovh_left"], rev["ovh_right"] = r["ovh_right"], r["ovh_left"]
            out_edges[b, flip_strand(sb)][a, flip_strand(sa)].append(rev)
            in_edges[a, flip_strand(sa)][b, flip_strand(sb)].append(rev)

    claimed = set()
    right_chains = defaultdict(list)
    left_chains = defaultdict(list)

    for chrom_seq in sorted(chrom_seqs):
        if not caps[chrom_seq, "right"]:
            cur = (chrom_seq, "+")
            for _ in range(max_chain):
                opts = sorted(
                    ((dst, rs) for dst, rs in out_edges[cur].items()
                     if dst[0] in unplaced and dst[0] not in claimed),
                    key=lambda kv: -len(kv[1]),
                )
                if not opts or len(opts[0][1]) < min_reads:
                    break
                (u, su), best_rs = opts[0]
                if len(opts) > 1 and len(best_rs) < dominance_ratio * len(opts[1][1]):
                    break
                rival_in = sorted((len(rs) for src, rs in in_edges[u, su].items() if src != cur), reverse=True)
                if rival_in and len(best_rs) < dominance_ratio * rival_in[0]:
                    break
                claimed.add(u)
                right_chains[chrom_seq].append((u, su, best_rs))
                out_end = "right" if su == "+" else "left"
                if caps[u, out_end]:
                    break
                cur = (u, su)

        if not caps[chrom_seq, "left"]:
            cur = (chrom_seq, "+")
            steps = []
            for _ in range(max_chain):
                opts = sorted(
                    ((src, rs) for src, rs in in_edges[cur].items()
                     if src[0] in unplaced and src[0] not in claimed),
                    key=lambda kv: -len(kv[1]),
                )
                if not opts or len(opts[0][1]) < min_reads:
                    break
                (u, su), best_rs = opts[0]
                if len(opts) > 1 and len(best_rs) < dominance_ratio * len(opts[1][1]):
                    break
                rival_out = sorted((len(rs) for dst, rs in out_edges[u, su].items() if dst != cur), reverse=True)
                if rival_out and len(best_rs) < dominance_ratio * rival_out[0]:
                    break
                claimed.add(u)
                steps.append((u, su, best_rs))
                out_end = "left" if su == "+" else "right"
                if caps[u, out_end]:
                    break
                cur = (u, su)
            left_chains[chrom_seq] = list(reversed(steps))

    return left_chains, right_chains, claimed


def oriented_tip(fasta, seq, strand, side, length):
    size = fasta.records[seq][0]
    w = min(length, size)
    if side == "suffix":
        raw = fasta.fetch(seq, size - w, size) if strand == "+" else reverse_complement(fasta.fetch(seq, 0, w))
    else:
        raw = fasta.fetch(seq, 0, w) if strand == "+" else reverse_complement(fasta.fetch(seq, size - w, size))
    return raw


def exact_suffix_prefix_overlap(left_tip, right_tip, min_ov=100):
    limit = min(len(left_tip), len(right_tip))
    for ov in range(limit, min_ov - 1, -1):
        if left_tip[-ov:] == right_tip[:ov]:
            return ov
    return 0


def graph_edges(path, lengths=None):
    edges = {}
    with open(path) as f:
        for line in f:
            if lengths is not None and line.startswith("S\t"):
                _, name, seq, *tags = line.rstrip().split("\t")
                lengths[name] = len(seq) if seq != "*" else int(next(t[5:] for t in tags if t.startswith("LN:i:")))
            elif line.startswith("L\t"):
                _, a, sa, b, sb, cigar, *_ = line.split()
                if re.fullmatch(r"\d+M", cigar):
                    edges[(a, sa), (b, sb)] = edges[(b, flip_strand(sb)), (a, flip_strand(sa))] = int(cigar[:-1])
    return edges


def align_local(targets, queries, args, folder, preset="asm20", extra_flags=()):
    ref = Path(folder) / "local.ref.fa"
    reads = Path(folder) / "local.q.fa"
    if isinstance(targets, str):
        targets = {"local": targets}
    with ref.open("w") as f:
        for name, seq in targets.items():
            write_fasta(f, name, [seq])
    with reads.open("w") as f:
        for name, seq in queries.items():
            write_fasta(f, name, [seq])
    paf = Path(folder) / "local.paf"
    t_loc = str(min(8, max(1, getattr(args, "threads", 1))))
    try:
        with paf.open("w") as f:
            subprocess.run([args.minimap2, "-x", preset, "-f", "100", "-c", "-t", t_loc, *extra_flags, str(ref), str(reads)],
                           stdout=f, stderr=subprocess.DEVNULL, check=True, timeout=30)
    except (subprocess.TimeoutExpired, subprocess.CalledProcessError):
        return []
    return list(read_paf(paf))


def gap_windows(args):
    from rye_stage_io import merge_intervals
    fa = Fasta(args.fasta)
    gaps = gap_intervals(fa)
    caps = terminal_telomere_caps(fa) if args.terminal else {}
    with open(args.out_fasta, "w") as out, open(args.out_bed, "w") as bed:
        for seq, length in fa.lengths().items():
            windows = [(max(0, a - args.pad), min(length, b + args.pad)) for a, b in gaps.get(seq, ())]
            if args.terminal:
                if seq in gaps:
                    if not caps[seq, "left"]:
                        windows.append((0, min(length, args.pad)))
                    if not caps[seq, "right"]:
                        windows.append((max(0, length - args.pad), length))
                elif length < 5_000_000:
                    windows.append((0, length))
            for a, b in merge_intervals(windows):
                name = f"{seq}__win__{a}__{b}"
                write_fasta(out, name, fa.chunks(seq, a, b))
                print(seq, a, b, name, sep="\t", file=bed)


def lift_window_paf(args):
    lengths = Fasta(args.target_fasta).lengths()
    with open(args.in_paf) as inp, open(args.out_paf, "w") as out:
        for line in inp:
            f = line.rstrip("\n").split("\t")
            seq, interval = f[5].rsplit("__win__", 1)
            a, b = map(int, interval.split("__"))
            x, y = int(f[7]), int(f[8])
            if not (0 <= a < b <= lengths[seq] and b - a == int(f[6]) and 0 <= x < y <= b - a):
                raise ValueError(f"Invalid window alignment: {f[5:9]}")
            f[5:9] = [seq, str(lengths[seq]), str(x + a), str(y + a)]
            out.write("\t".join(f) + "\n")


def delta_clusters(items):
    clusters = []
    for item in sorted(items, key=lambda r: (r[3], r[0], r[1])):
        if not clusters:
            clusters.append([])
        group = clusters[-1]
        if group:
            center = group[(len(group) - 1) // 2][3]
            if item[3] - center > max(1800, 0.22 * abs(center)):
                group = []
                clusters.append(group)
        group.append(item)

    def rank(group):
        mid = median(r[3] for r in group)
        hifi_n = sum(r[0] == "HiFi" for r in group)
        return (len(group) >= 2, hifi_n > 0, len(group), -median(abs(r[3] - mid) for r in group))

    return sorted(clusters, key=rank, reverse=True)


def flank_dovetail_bridges(fasta, keys, records, args, folder):
    """Tier 1a-plus: Detect high-identity undeclared contig suffix-prefix dovetail overlaps."""
    out = {}
    size_map = fasta.lengths()
    for key in keys:
        seq, a, b = key
        size = size_map[seq]
        wL = min(80_000, a)
        wR = min(80_000, size - b)
        if wL < 2000 or wR < 2000:
            continue
        left = fasta.fetch(seq, a - wL, a)
        right = fasta.fetch(seq, b, b + wR)
        hits = [h for h in align_local(left, {"right": right}, args, folder, preset="asm20", extra_flags=("--secondary=yes", "-N", "20"))
                if h.strand == "+"]
        cands = []
        for h in hits:
            ovh_L = len(left) - h.end
            ovh_R = h.qstart
            aln_len = h.qend - h.qstart
            if aln_len < 1500 or ovh_L > 25_000 or ovh_R > 25_000 or h.identity < 0.985:
                continue
            ov_seq = right[h.qstart:h.qend]
            if is_low_complexity(ov_seq):
                continue
            score = h.matches - (ovh_L + ovh_R)
            cands.append((score, h, ovh_L, ovh_R, aln_len))
        if not cands:
            continue
        cands.sort(key=lambda x: x[0], reverse=True)
        best_sc, best_h, ovh_L, ovh_R, aln_len = cands[0]
        # Reject ambiguous tandem shifts
        if len(cands) > 1 and cands[1][1].matches >= 0.85 * best_h.matches and abs((cands[1][2] + cands[1][1].qend) - (ovh_L + best_h.qend)) > 500:
            continue
        read_qds = [int(r["q_delta"]) for r in records.get(key, ())]
        total_trim = ovh_L + best_h.qend
        read_agrees = any(abs((-total_trim) - qd) <= max(3500, 0.35 * total_trim) for qd in read_qds)
        clean_tip = (ovh_L <= 250 and ovh_R <= 250 and aln_len >= 2000 and best_h.identity >= 0.992)
        long_high_id = (aln_len >= 12_000 and best_h.identity >= 0.990 and (ovh_L + ovh_R) <= 28_000)
        if clean_tip or long_high_id or read_agrees:
            out[key] = ("", ovh_L, best_h.qend, "tier1a_flank_dovetail", len(read_qds))
    return out


def project_anchored_slices(left_ref, right_ref, group, args, folder):
    """Align left_ref & right_ref independently against candidate read segments, pick common (LT, RT)
    genomic trim points (advancing past any negative dovetail overlap), and project exact [a-LT, b+RT] slices."""
    wL, wR = len(left_ref), len(right_ref)
    if wL < 1500 or wR < 1500:
        return None
    has_ont = any(r[0] != "HiFi" for r in group)
    preset = "map-ont" if has_ont else "asm20"
    queries = {f"r{i}": r[2] for i, r in enumerate(group) if r[2]}
    if not queries:
        return None
    # Align left_ref and right_ref separately so tandem copies on one flank never starve -N slots of the other flank
    hits_L = align_local({"left": left_ref}, queries, args, folder, preset=preset, extra_flags=("--secondary=yes", "-N", "15"))
    hits_R = align_local({"right": right_ref}, queries, args, folder, preset=preset, extra_flags=("--secondary=yes", "-N", "15"))
    by_r = defaultdict(lambda: {"left": [], "right": []})
    for h in itertools.chain(hits_L, hits_R):
        if h.strand != "+":
            continue
        idx = int(h.query[1:])
        is_hifi = (group[idx][0] == "HiFi")
        min_id = 0.85 if is_hifi else 0.75
        min_aln = 1000
        if h.identity < min_id or (h.end - h.start) < min_aln:
            continue
        ovh = (wL - h.end) if h.target == "left" else h.start
        if ovh <= min(60_000, (wL if h.target == "left" else wR) - 1000):
            by_r[idx][h.target].append((h.matches - ovh, ovh, h))

    anchored = []
    for idx in sorted(by_r):
        if not by_r[idx]["left"] or not by_r[idx]["right"]:
            continue
        top_L = sorted(by_r[idx]["left"], key=lambda x: x[0], reverse=True)[:6]
        top_R = sorted(by_r[idx]["right"], key=lambda x: x[0], reverse=True)[:6]
        best_pair = None
        for scL, lt_i, hL in top_L:
            for scR, rt_i, hR in top_R:
                if hR.qend <= hL.qend + 250 or hL.qstart >= hR.qstart - 250:
                    continue
                pair_sc = scL + scR
                if best_pair is None or pair_sc > best_pair[0]:
                    best_pair = (pair_sc, lt_i, rt_i, hL, hR)
        if best_pair is not None:
            _, lt_i, rt_i, hL, hR = best_pair
            anchored.append((idx, lt_i, rt_i, hL, hR))
    if not anchored:
        return None

    # Common reference cut points covered by the anchored reads: LT = max(lt_i), RT = max(rt_i).
    # If left & right overlap on the read (qL > qR), advance RT (and LT if needed) past the overlap so 0 <= qL <= qR.
    cur = anchored
    while cur:
        LT = max(x[1] for x in cur)
        RT = max(x[2] for x in cur)
        max_LT_cov = min(wL - x[3].start for x in cur)
        max_RT_cov = min(x[4].end for x in cur)

        for _ in range(3):
            cut_L = wL - LT
            cut_R = RT
            overlaps = []
            for idx, lt_i, rt_i, hL, hR in cur:
                if hL.start <= cut_L <= hL.end and hR.start <= cut_R <= hR.end:
                    qL = projection(hL, cut_L, right=False)
                    qR = projection(hR, cut_R, right=True)
                    if qL is not None and qR is not None and qL > qR:
                        overlaps.append(qL - qR)
            if not overlaps:
                break
            need = max(overlaps) + 250
            add_R = min(max(0, max_RT_cov - RT), need)
            RT += add_R
            rem = need - add_R
            if rem > 0:
                LT += min(max(0, max_LT_cov - LT), rem)

        cut_L = wL - LT
        cut_R = RT
        sliced = []
        for idx, lt_i, rt_i, hL, hR in cur:
            if not (hL.start <= cut_L <= hL.end and hR.start <= cut_R <= hR.end):
                continue
            qL = projection(hL, cut_L, right=False)
            qR = projection(hR, cut_R, right=True)
            seq_s = group[idx][2]
            if qL is None or qR is None or not (0 <= qL <= qR <= len(seq_s)):
                continue
            sliced.append((group[idx][0], group[idx][1], seq_s[qL:qR]))
        if len(sliced) == len(cur) or len(sliced) >= max(2, len(cur) - 1) or len(cur) <= 1:
            if sliced:
                return LT, RT, sliced
            break
        worst = max(cur, key=lambda x: x[1] + x[2])
        cur = [x for x in cur if x[0] != worst[0]]
    return None


def local_closure(fasta, key, parts, rows, args, folder):
    seq, a, b = key
    by_id = {(r["tech"], r["read"]): r for r in rows}
    items = [(t, n, s, int(by_id[t, n]["q_delta"])) for t, n, s in parts if (t, n) in by_id]
    if not items:
        return None, 0, 0, "no_supported_bridge", 0
    size = fasta.records[seq][0]
    wL = min(75_000, a)
    wR = min(75_000, size - b)
    left_wide = fasta.fetch(seq, a - wL, a)
    right_wide = fasta.fetch(seq, b, b + wR)

    for group in delta_clusters(items):
        n = len(group)
        mid = median(r[3] for r in group)

        # Tier 2: Read-corroborated direct dovetail overlap (supports negative or small positive mid)
        if n >= 2 and mid <= 5000 and wL >= 2000 and wR >= 2000:
            cands = []
            for h in align_local(left_wide, {"right": right_wide}, args, folder, preset="asm20", extra_flags=("--secondary=yes", "-N", "20")):
                trim = len(left_wide) - h.end
                if (h.strand == "+" and 0 <= trim <= 35_000 and h.qstart <= 35_000
                        and h.qend - h.qstart >= 500 and h.identity >= (0.980 if n == 2 else 0.968)
                        and abs((trim + h.qend) + mid) <= max(3000, 0.30 * max(abs(mid), trim + h.qend))
                        and not is_low_complexity(right_wide[h.qstart:h.qend])):
                    cands.append((h.matches - 0.5 * (trim + h.qstart), trim, h.qend, h.matches))
            if cands:
                cands.sort(reverse=True)
                best_sc, lt, rt, best_m = cands[0]
                near_top = [c for c in cands if c[3] >= 0.90 * best_m]
                if all(abs((c[1] + c[2]) - (lt + rt)) <= 600 for c in near_top):
                    return "", lt, rt, "tier2_read_dovetail", n

        # Tier 3a & 3b: Common-coordinate projected POA consensus (or single high-accuracy HiFi/UL fallback)
        two_ont = (n == 2 and all(r[0] != "HiFi" for r in group))
        proj = None
        if not (two_ont and abs(group[0][3] - group[1][3]) > max(1800, 0.25 * abs(mid))):
            proj = project_anchored_slices(left_wide, right_wide, group, args, folder)

        if proj is not None:
            LT, RT, sliced = proj
            if len(sliced) >= 2:
                lengths = [len(p) for _, _, p in sliced]
                med_l = median(lengths)
                coherent = [x for x in sliced if abs(len(x[2]) - med_l) <= max(900, 0.20 * med_l)]
                if len(coherent) >= 2:
                    cons, _, count = consensus(coherent, args.abpoa, folder, min_reads=2, force_poa=True, len_tol=0.18)
                    if cons is not None and len(cons) <= 160_000:
                        tight_pair = (len(coherent) == 2 and abs(len(coherent[0][2]) - len(coherent[1][2])) <= max(350, 0.06 * med_l))
                        if len(coherent) >= 3 or tight_pair or abs(len(cons) - LT - RT - mid) <= max(4500, 0.35 * max(abs(mid), len(cons))):
                            return cons, LT, RT, "tier3_anchored_poa", count
            if len(sliced) == 1:
                st_tech, st_read, patch = sliced[0]
                qd0 = int(by_id[st_tech, st_read]["q_delta"])
                orig_seq = next((s for t, nm, s, _ in group if t == st_tech and nm == st_read), "")
                if len(patch) <= 85_000 and not is_low_complexity(patch):
                    if st_tech == "HiFi":
                        return patch, LT, RT, "tier3b_single_hifi_anchored", 1
                    elif n == 1 and len(orig_seq) >= 18_000 and abs(len(patch) - LT - RT - qd0) <= max(2500, 0.25 * max(abs(qd0), len(patch))):
                        return patch, LT, RT, "tier3b_single_ont_ul_anchored", 1

        # Tier 3c: Direct genome-wide Winnowmap CIGAR cut fallback for multi-read clusters in repetitive flanks
        if n >= 2:
            direct_slices = []
            for t, nm, s, _ in group:
                rec = by_id.get((t, nm))
                if not rec or "left_cut" not in rec or "right_cut" not in rec:
                    continue
                lc, rc = int(rec["left_cut"]), int(rec["right_cut"])
                if 0 <= lc <= rc <= len(s):
                    sub_p = s[lc:rc]
                    if len(sub_p) <= 120_000 and not (sub_p and is_low_complexity(sub_p)):
                        direct_slices.append((t, nm, sub_p))
            has_hifi_d = any(t == "HiFi" for t, _, _ in direct_slices)
            if len(direct_slices) >= (2 if has_hifi_d else 3):
                med_d = median(len(p) for _, _, p in direct_slices)
                coh_d = [x for x in direct_slices if abs(len(x[2]) - med_d) <= max(700, 0.16 * med_d)]
                if len(coh_d) >= (2 if has_hifi_d else 3):
                    cons_d, _, cnt_d = consensus(coh_d, args.abpoa, folder, min_reads=2, force_poa=True, len_tol=0.18)
                    if cons_d is not None and len(cons_d) <= 120_000:
                        return cons_d, 0, 0, "tier3c_direct_cigar_poa", cnt_d

    return None, 0, 0, "no_supported_bridge", 0


def aligned_flanks(fasta, keys, reference, width, args, folder):
    queries = Path(folder) / "flanks.fa"
    with queries.open("w") as f:
        for i, (seq, a, b) in enumerate(keys):
            for side, lo, hi in [("L", max(0, a - width), a), ("R", b, min(fasta.records[seq][0], b + width))]:
                write_fasta(f, f"{i}{side}", fasta.chunks(seq, lo, hi))
    path = Path(folder) / "flanks.paf"
    with path.open("w") as out:
        subprocess.run([args.minimap2, "-x", "asm5", "-c", "-N", "50", "-I", "16G", "-t", str(args.threads),
                        str(reference), str(queries)], stdout=out, stderr=subprocess.DEVNULL, check=True)
    for h in read_paf(path):
        key, side = keys[int(h.query[:-1])], h.query[-1]
        start, end = (h.start, h.end) if h.strand == "+" else (h.tlen - h.end, h.tlen - h.start)
        yield key, side, h, end if side == "L" else start, h.qlen - h.qend if side == "L" else h.qstart


def oriented_fetch(fasta, node, a, b):
    seq, strand = node
    if strand == "+":
        return fasta.fetch(seq, a, b)
    size = fasta.records[seq][0]
    return reverse_complement(fasta.fetch(seq, size - b, size - a))


def unitig_bridges(fasta, keys, args, folder):
    if not keys or not args.utg_gfa:
        return {}
    anchors = defaultdict(set)
    for key, side, h, pos, clip in aligned_flanks(fasta, keys, args.utg_fasta, 35_000, args, folder):
        if h.identity >= 0.992 and (h.qend - h.qstart) >= 8_000 and clip <= 25_000:
            if 0 <= pos <= h.tlen:
                anchors[key, side].add(((h.target, h.strand), pos, clip))
    graph = defaultdict(list)
    for (u, v), n in graph_edges(args.utg_gfa).items():
        graph[u].append((v, n))
    utg = Fasta(args.utg_fasta)
    out = {}
    for key in keys:
        left, right = anchors[key, "L"], anchors[key, "R"]
        if not (0 < len(left) <= 6 and 0 < len(right) <= 6):
            continue
        found = {}
        stack = [(u, a, lt, "", (u,)) for u, a, lt in left]
        while stack and len(found) < 3:
            u, a, lt, seq, path = stack.pop()
            for dst, b, rt in right:
                if dst == u and a <= b and len(seq) + b - a <= 250_000:
                    cand_seq = seq + oriented_fetch(utg, u, a, b)
                    if not is_low_complexity(cand_seq):
                        found[cand_seq, lt, rt] = True
            size = utg.records[u[0]][0]
            if len(path) > 12 or len(seq) + size - a > 250_000:
                continue
            prefix = seq + oriented_fetch(utg, u, a, size)
            for v, n in graph[u]:
                if v not in path and 0 < n < min(size, utg.records[v[0]][0]) and oriented_fetch(utg, u, size - n, size) == oriented_fetch(utg, v, 0, n):
                    stack.append((v, n, lt, prefix, path + (v,)))
        if len(found) == 1:
            (patch, lt, rt), = found.keys()
            if re.fullmatch("[ACGT]*", patch):
                out[key] = (patch, lt, rt, len(left) == len(right) == 1)
    return out


def donor_bridges(fasta, keys, donor_paths, args, folder):
    proposals = defaultdict(dict)
    if not keys:
        return {}
    min_id = min(args.donor_min_identity, 0.990)
    min_flank = min(args.donor_min_flank, 10_000)
    for reference in donor_paths:
        if not Path(reference).is_file() or Path(reference).stat().st_size == 0:
            continue
        donor = Fasta(reference)
        anchors = defaultdict(lambda: defaultdict(set))
        for key, side, h, pos, clip in aligned_flanks(fasta, keys, reference, 50_000, args, folder):
            if h.identity >= min_id and (h.qend - h.qstart) >= min_flank and clip <= 25_000:
                anchors[key, h.target, h.strand][side].add((pos, clip, h.identity, h.qend - h.qstart))
        for (key, name, strand), sides in anchors.items():
            for (x, lt, lid, lb), (y, rt, rid, rb) in itertools.product(sides["L"], sides["R"]):
                if not -35_000 <= y - x - lt - rt <= args.donor_max_patch:
                    continue
                rt_eff = rt
                if y < x:
                    ov = x - y
                    redundant = oriented_fetch(donor, (name, strand), y, x)
                    b_pos = key[2] + rt_eff
                    if b_pos + ov > fasta.records[key[0]][0]:
                        continue
                    ref_right = fasta.fetch(key[0], b_pos, b_pos + ov)
                    if sum(c1 == c2 for c1, c2 in zip(ref_right, redundant)) < 0.985 * ov:
                        continue
                    rt_eff += ov
                patch = oriented_fetch(donor, (name, strand), x, max(x, y))
                if re.fullmatch("[ACGT]*", patch) and not (patch and is_low_complexity(patch)):
                    proposal = (patch, lt, rt_eff)
                    score = (round(min(lid, rid), 4), min(lb, rb) - (lt + rt))
                    proposals[key][proposal] = max(score, proposals[key].get(proposal, (0, -10**9)))
    result = {}
    for key, scores in proposals.items():
        sizes = [len(seq) - lt - rt for seq, lt, rt in scores]
        med_sz = median(sizes)
        if max(sizes) - min(sizes) > max(1000, 0.10 * abs(med_sz)):
            continue
        best = max(scores.values())
        winners = [proposal for proposal, score in scores.items() if score == best]
        if len(winners) == 1:
            result[key] = winners[0]
        else:
            # Pick shortest trim among tied top proposals
            winners.sort(key=lambda p: (p[1] + p[2], len(p[0])))
            result[key] = winners[0]
    return result


def fill(args):
    fasta = Fasta(args.fasta)
    sunk = Bed(args.sunk) if getattr(args, "sunk", "") and Path(args.sunk).is_file() else None
    rows = list(read_table(args.evidence))
    term_rows = list(read_table(args.terminal_evidence)) if args.terminal_evidence and Path(args.terminal_evidence).is_file() else []

    by_gap = defaultdict(list)
    by_term = defaultdict(list)
    usable_term_rows = [
        r for r in term_rows
        if -60_000 <= int(r["q_delta"]) <= 150_000
    ]
    for tech, reads in args.reads:
        gap_sub = [row for row in rows if row["tech"] == tech]
        term_sub = [row for row in usable_term_rows if row["tech"] == tech]
        if gap_sub:
            for key, evidence in selected_segments(
                reads, gap_sub, lambda r: (r["seq"], int(r["gap_start"]), int(r["gap_end"]))
            ).items():
                by_gap[key].extend(evidence)
        if term_sub:
            for key, evidence in selected_segments(
                reads, term_sub, lambda r: (r["left_seq"], r["left_strand"], r["right_seq"], r["right_strand"])
            ).items():
                by_term[key].extend(evidence)

    left_chains, right_chains, claimed_unplaced = (
        select_terminal_chains(fasta, term_rows, max(3, args.min_reads) if args.agp else args.min_reads) if term_rows else ({}, {}, set())
    )

    gaps = gap_intervals(fasta)
    results = []
    term_audit = []

    with open(args.out, "w") as handle, TemporaryDirectory(dir=Path(args.out).parent) as folder:
        from stage3_sunk_graph_scaffold import agp_rows
        lengths = {}
        edge = graph_edges(args.contig_gfa, lengths) if args.contig_gfa else {}
        direct = {}
        if args.agp:
            for chrom, rr in agp_rows(args.agp).items():
                for i, g in enumerate(rr[1:-1], 1):
                    if g[4] not in ("N", "U") or chrom not in gaps:
                        continue
                    a, b = int(g[1]) - 1, int(g[2])
                    l, r = rr[i - 1], rr[i + 1]
                    if l[4] != "W" or r[4] != "W":
                        continue
                    ov = edge.get(((l[5], l[8]), (r[5], r[8])), 0)
                    if not 0 < ov < min(int(l[2]) - int(l[1]) + 1, int(r[2]) - int(r[1]) + 1):
                        continue
                    if (int(l[7]) != lengths[l[5]] if l[8] == "+" else int(l[6]) != 1):
                        continue
                    if (int(r[6]) != 1 if r[8] == "+" else int(r[7]) != lengths[r[5]]):
                        continue
                    left, right = fasta.fetch(chrom, a - ov, a), fasta.fetch(chrom, b, b + ov)
                    if sum(x == y and x in "ACGT" for x, y in zip(left, right)) >= 0.99 * ov:
                        direct[chrom, a, b] = ov

        records = defaultdict(list)
        for row in rows:
            records[row["seq"], int(row["gap_start"]), int(row["gap_end"])].append(row)

        keys = [(seq, a, b) for seq, ranges in gaps.items() for a, b in ranges]
        closures = {key: ("", 0, n, "tier1_contig_overlap", 0) for key, n in direct.items()}

        # Tier 1a-plus: Direct high-identity flank-to-flank dovetail overlap
        pending = [k for k in keys if k not in closures]
        for key, closure in flank_dovetail_bridges(fasta, pending, records, args, folder).items():
            closures[key] = closure

        # Tier 1b: Relaxed p_utg GFA path walk
        pending = [k for k in keys if k not in closures]
        paths = unitig_bridges(fasta, pending, args, folder)
        for key, (patch, lt, rt, unique) in paths.items():
            seq, a, b = key
            a_eff, b_eff = a - lt, b + rt
            target = fasta.fetch(seq, max(0, a_eff - 2000), a_eff) + patch + fasta.fetch(seq, b_eff, min(fasta.records[seq][0], b_eff + 2000))
            reads = {str(i): s for i, (_, _, s) in enumerate(by_gap[key])}
            hits = align_local(target, reads, args, folder, "map-ont") if reads else []
            verified = {h.query for h in hits if h.strand == "+" and h.start <= 500 and h.end >= len(target) - 500 and h.identity >= 0.90 and h.matches >= 0.85 * len(target)}
            if verified or unique:
                status = "tier1_unitig_path_read_verified" if verified else "tier1_unitig_graph_unique"
                closures[key] = (patch, lt, rt, status, len(verified))

        # Tier 1.5: Unplaced primary contigs + hap1 + hap2 donor bridges
        chrom_seqs = set(assembly_chromosomes(fasta).values())
        free_unplaced = [u for u in fasta.records if u not in chrom_seqs and u not in claimed_unplaced]
        donor_paths = []
        if free_unplaced:
            unp_fa = Path(folder) / "free_unplaced_donors.fa"
            with unp_fa.open("w") as uf:
                for u in free_unplaced:
                    write_fasta(uf, u, fasta.chunks(u))
            donor_paths.append(str(unp_fa))
        donor_paths.extend(args.donor_fasta)

        pending = [k for k in keys if k not in closures]
        for key, (patch, lt, rt) in donor_bridges(fasta, pending, donor_paths, args, folder).items():
            closures[key] = (patch, lt, rt, "tier1_5_donor_contig", 0)

        # Tier 2 & 3: Reference-coordinate-projected read dovetail + abpoa + single HiFi/UL rescue
        for key in keys:
            if key in closures:
                continue
            if args.agp:
                closures[key] = local_closure(fasta, key, by_gap[key], records[key], args, folder)
            else:
                patch, status, count = consensus(by_gap[key], args.abpoa, folder, args.min_reads)
                closures[key] = (patch, 0, 0, status, count)

        # Final SUNk single-copy preservation guard across all non-Tier1a closures
        if sunk is not None:
            for key in list(closures):
                patch, lt, rt, status, count = closures[key]
                if patch is None or status == "tier1_contig_overlap":
                    continue
                seq_name, a, b = key
                if status in ("tier1a_flank_dovetail", "tier2_read_dovetail"):
                    # In dovetail overlap (patch==""), [b+ovh_R .. b+rt] is an identical copy of left flank; check unaligned lt only
                    if lt > 500 and sunk.overlap(seq_name, max(0, a - lt), a) > max(1200, int(0.15 * lt)):
                        closures[key] = (None, 0, 0, "rejected_sunk_loss", 0)
                elif not trim_preserves_sunk(sunk, fasta, seq_name, a, b, lt, rt, patch):
                    closures[key] = (None, 0, 0, "rejected_sunk_loss", 0)

        def filled_chunks(seq_name, strand="+", trim_left=0, trim_right=0):
            previous = trim_left
            end_limit = fasta.records[seq_name][0] - trim_right
            ranges = gaps.get(seq_name, [])
            for i, (a, b) in enumerate(ranges):
                key = (seq_name, a, b)
                patch, lt, rt, status, count = closures[key]
                limit = ranges[i + 1][0] if i + 1 < len(ranges) else end_limit
                if a - lt < previous or b + rt > limit:
                    patch, lt, rt, status, count = None, 0, 0, "overlapping_edit", 0
                if previous > a:
                    raise ValueError(f"Terminal edit crosses internal gap at {key}")
                yield from fasta.chunks(seq_name, previous, a - lt)
                yield fasta.fetch(seq_name, a, b) if patch is None else patch
                previous = b + rt
                parts = by_gap[key]
                results.append((seq_name, a, b, status, count, sum(t.startswith("ONT") for t, _, _ in parts),
                                sum(t == "HiFi" for t, _, _ in parts), "" if patch is None else len(patch), lt, rt))
            yield from fasta.chunks(seq_name, previous, end_limit)

        def resolve_junction(l_seq, l_st, r_seq, r_st, bridge_rows):
            """Close terminal cap junctions gaplessly via exact overlap, minimap2 dovetail, or anchored POA."""
            l_tip = oriented_tip(fasta, l_seq, l_st, "suffix", 60_000)
            r_tip = oriented_tip(fasta, r_seq, r_st, "prefix", 60_000)
            med_delta = median(int(r["q_delta"]) for r in bridge_rows)

            # 1) Exact 0-overhang suffix-prefix overlap
            if med_delta < 500:
                ov = exact_suffix_prefix_overlap(l_tip, r_tip, min_ov=100)
                if ov > 0:
                    return "", 0, ov, f"exact_overlap_{ov}bp", len(bridge_rows)

            # 2) minimap2 asm20 suffix-prefix dovetail overlap (handles 1..5000bp noisy tip overhangs like chr5A->ptg000394l!)
            if med_delta <= 5_000 and len(l_tip) >= 2000 and len(r_tip) >= 2000:
                cands = []
                for h in align_local(l_tip, {"right": r_tip}, args, folder, preset="asm20", extra_flags=("--secondary=yes", "-N", "20")):
                    lt_ovh = len(l_tip) - h.end
                    rt_ovh = h.qstart
                    aln = h.qend - h.qstart
                    if (h.strand == "+" and lt_ovh <= 10_000 and rt_ovh <= 10_000 and aln >= 500
                            and h.identity >= 0.980 and not is_low_complexity(r_tip[h.qstart:h.qend])
                            and abs(-(lt_ovh + h.qend) - med_delta) <= max(3000, 0.30 * max(abs(med_delta), lt_ovh + h.qend))):
                        cands.append((h.matches - (lt_ovh + rt_ovh), lt_ovh, h.qend, aln))
                if cands:
                    cands.sort(reverse=True)
                    _, lt_ovh, rt_trim, aln = cands[0]
                    return "", lt_ovh, rt_trim, f"dovetail_overlap_{aln}bp", len(bridge_rows)

            # 3) Anchored multi-read POA across terminal bridge reads
            canon_key = (l_seq, l_st, r_seq, r_st)
            parts = by_term.get(canon_key, [])
            if not parts:
                rev_key = (r_seq, flip_strand(r_st), l_seq, flip_strand(l_st))
                parts = [(t, rd, reverse_complement(p)) for t, rd, p in by_term.get(rev_key, [])]
            if parts:
                group = [(t, rd, p, int(med_delta)) for t, rd, p in parts if p]
                proj = project_anchored_slices(l_tip, r_tip, group, args, folder)
                if proj is not None:
                    LT, RT, sliced = proj
                    if len(sliced) >= 2:
                        med_t = median(len(p) for _, _, p in sliced)
                        coh_t = [x for x in sliced if abs(len(x[2]) - med_t) <= max(800, 0.22 * med_t)]
                        if len(coh_t) >= 2:
                            cons, _, count = consensus(coh_t, args.abpoa, folder, min_reads=2, force_poa=True, len_tol=0.22)
                            if cons is not None and len(cons) <= 150_000:
                                return cons, LT, RT, "gapless_anchored_poa", count

            return "N" * 100, 0, 0, "scaffold_read_bridge_100N", len(bridge_rows)

        for name in fasta.records:
            if name in claimed_unplaced:
                continue

            def full_pieces():
                l_chain = left_chains.get(name, [])
                r_chain = right_chains.get(name, [])

                l_resolved = []
                for idx, (u, su, b_rows) in enumerate(l_chain):
                    nxt_seq, nxt_st = (l_chain[idx + 1][0], l_chain[idx + 1][1]) if idx + 1 < len(l_chain) else (name, "+")
                    sep, lt_trim, ov_trim, j_status, sup = resolve_junction(u, su, nxt_seq, nxt_st, b_rows)
                    ont_n = sum(r["tech"].startswith("ONT") for r in b_rows)
                    hifi_n = sum(r["tech"] == "HiFi" for r in b_rows)
                    term_audit.append((name, "left", u, fasta.records[u][0], su, j_status, sup, ont_n, hifi_n, len(sep), ov_trim, lt_trim))
                    l_resolved.append((u, su, sep, lt_trim, ov_trim))

                r_resolved = []
                prev_seq, prev_st = name, "+"
                for u, su, b_rows in r_chain:
                    sep, lt_trim, ov_trim, j_status, sup = resolve_junction(prev_seq, prev_st, u, su, b_rows)
                    ont_n = sum(r["tech"].startswith("ONT") for r in b_rows)
                    hifi_n = sum(r["tech"] == "HiFi" for r in b_rows)
                    term_audit.append((name, "right", u, fasta.records[u][0], su, j_status, sup, ont_n, hifi_n, len(sep), ov_trim, lt_trim))
                    r_resolved.append((u, su, sep, lt_trim, ov_trim))
                    prev_seq, prev_st = u, su

                trim_prefix = 0
                for u, su, sep, lt_trim, ov_trim in l_resolved:
                    ulen = fasta.records[u][0]
                    if su == "+":
                        yield from fasta.chunks(u, trim_prefix, ulen - lt_trim, "+")
                    else:
                        yield from fasta.chunks(u, lt_trim, ulen - trim_prefix, "-")
                    if sep:
                        yield sep
                    trim_prefix = ov_trim

                chr_right_trim = r_resolved[0][3] if r_resolved else 0
                yield from filled_chunks(name, "+", trim_left=trim_prefix, trim_right=chr_right_trim)

                for idx, (u, su, sep, lt_trim, ov_trim) in enumerate(r_resolved):
                    nxt_lt = r_resolved[idx + 1][3] if idx + 1 < len(r_resolved) else 0
                    ulen = fasta.records[u][0]
                    if sep:
                        yield sep
                    if su == "+":
                        yield from fasta.chunks(u, ov_trim, ulen - nxt_lt, "+")
                    else:
                        yield from fasta.chunks(u, nxt_lt, ulen - ov_trim, "-")

            write_fasta(handle, name, full_pieces())

    write_table(args.audit, ("seq", "start", "end", "status", "support", "ont_reads",
                             "hifi_reads", "patch_bp", "left_trimmed_bp", "trimmed_bp"), results)
    if args.terminal_audit:
        write_table(args.terminal_audit,
                    ("chromosome", "side", "bridged_scaffold", "scaffold_bp", "strand",
                     "junction_status", "supporting_reads", "ont_reads", "hifi_reads",
                     "inserted_bp", "trimmed_overlap_bp", "left_trimmed_bp"),
                    term_audit)


def edit_events(original, gaprows, termrows):
    by = defaultdict(list)
    for c in assembly_chromosomes(original).values():
        terms = [r for r in termrows if r["chromosome"] == c]
        left = [(r["bridged_scaffold"], r["strand"], r) for r in terms if r["side"] == "left"]
        right = [(r["bridged_scaffold"], r["strand"], r) for r in terms if r["side"] == "right"]
        blocks = left + [(c, "+", None)] + right
        pos = prev_rt = 0
        for i, (seq, st, rec) in enumerate(blocks):
            size = original.records[seq][0]
            j_next = None
            if i + 1 < len(blocks):
                _, _, nrec = blocks[i + 1]
                j_next = rec if i < len(left) else nrec
            next_lt = int(j_next.get("left_trimmed_bp") or 0) if j_next else 0

            if seq == c:
                delta = 0
                for r in gaprows:
                    if r["seq"] != c or r["patch_bp"] == "":
                        continue
                    a = int(r["start"]) - int(r.get("left_trimmed_bp") or 0)
                    b = int(r["end"]) + int(r["trimmed_bp"])
                    x = pos - prev_rt + a + delta
                    n = int(r["patch_bp"])
                    by[c].append((x, x + n, "gap", seq, "+", a, b, "", "", 0, 0))
                    delta += n - (b - a)
                size += delta
            pos += size - prev_rt - next_lt
            if i + 1 == len(blocks):
                break
            dest, ds, _ = blocks[i + 1]
            n = int(j_next["inserted_bp"])
            prev_rt = int(j_next["trimmed_overlap_bp"])
            size_right = original.records[dest][0]
            a, b = (0, prev_rt) if ds == "+" else (size_right - prev_rt, size_right)
            size_left = original.records[seq][0]
            la, lb = (size_left - next_lt, size_left) if st == "+" else (0, next_lt)
            by[c].append((pos, pos + n, j_next["side"], dest, ds, a, b, seq, st, la, lb))
            pos += n
    return by


def verify_patches(args):
    import competitive_ont
    original, filled = Fasta(args.original), Fasta(args.filled)
    rejected = competitive_ont.verify(args, original, filled, args.hifi_bins)
    if not any(rejected.values()):
        return
    restore_edits(original, filled, rejected, args.out)


def restore_edits(original, filled, rejected, output):
    def emit(f, name, orientation, pieces):
        def chunks():
            for fasta, s, a, b, st in (pieces if orientation == "+" else reversed(pieces)):
                yield from fasta.chunks(s, a, b, st if orientation == "+" else flip_strand(st))
        write_fasta(f, name, chunks())

    with open(output, "x") as f:
        for c in filled.records:
            pos = 0
            pieces = []
            label = c
            orient = "+"
            for x, y, kind, seq, st, a, b, left, ls, la, lb in sorted(rejected[c]):
                if x < pos:
                    raise ValueError("Overlapping patch reversions")
                pieces.append((filled, c, pos, x, "+"))
                if kind != "gap":
                    if la < lb:
                        pieces.append((original, left, la, lb, ls))
                    emit(f, left if kind == "left" else label, ls if kind == "left" else orient, pieces)
                    pieces = []
                    label, orient = (c, "+") if kind == "left" else (seq, st)
                pieces.append((original, seq, a, b, st))
                pos = y
            pieces.append((filled, c, pos, filled.records[c][0], "+"))
            emit(f, label, orient, pieces)


def yak_counts(path):
    with open(path) as handle:
        return {f[1]: tuple(map(int, f[3:5])) for f in map(str.split, handle) if f and f[0] == "SQ"}


def select_polish(args):
    before, after = Fasta(args.before), Fasta(args.after)
    if before.records.keys() != after.records.keys():
        raise ValueError("NextPolish2 output has missing or additional sequence IDs")
    tables = [(k, yak_counts(a), yak_counts(b)) for k, a, b in args.qv]
    audit = []
    with open(args.out, "w") as output:
        for name in before.records:
            status = "accept"
            for k, baseline, polished in tables:
                old_total, old_supported = baseline.get(name, (0, 0))
                new_total, new_supported = polished.get(name, (0, 0))
                verdict = "nondecreasing"
                if not old_total or not new_total:
                    verdict = "not_evaluable"
                    status = "retain_before"
                elif new_supported * old_total < old_supported * new_total:
                    verdict = "lower_support"
                    status = "retain_before"
                audit.append((name, k, old_supported, old_total, new_supported, new_total, verdict))
            # Whole-chromosome k-mer support cannot validate a new connection.
            # NextPolish2 removed 100-N gaps on the Zavitan v5 candidate.
            gap_check = "not_chromosome"
            if re.fullmatch(r"chr[1-7][AB]", name):
                old_gaps = [y-x for x,y in n_runs(before, name)]
                new_gaps = [y-x for x,y in n_runs(after, name)]
                gap_check = "unchanged"
                if old_gaps != new_gaps:
                    status = "retain_before"
                    gap_check = f"gap_runs_changed:{len(old_gaps)}->{len(new_gaps)}"
            selected = after if status == "accept" else before
            write_fasta(output, name, selected.chunks(name))
            for i in range(len(tables)):
                audit[-i - 1] += (status, gap_check)
    write_table(args.audit, ("seq", "k", "before_supported", "before_total", "after_supported",
                             "after_total", "evidence", "decision", "gap_check"), audit)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(required=True)
    p = sub.add_parser("collect")
    for name in ("fasta", "sunk", "evidence"):
        p.add_argument(name)
    p.add_argument("--split-reads", action="store_true")
    p.add_argument("--paf", action="append", nargs=2, required=True, metavar=("TECH", "PAF"))
    p.add_argument("--terminal-evidence", default="", help="Optional output TSV for single-molecule terminal bridges")
    p.add_argument("--mapq", type=int, default=30)
    p.add_argument("--term-mapq", type=int, default=20)
    p.add_argument("--identity", type=float, default=0.85)
    p.add_argument("--flank", type=int, default=100_000)
    p.add_argument("--min-flank", type=int, default=5_000)
    p.add_argument("--term-min-span", type=int, default=10_000)
    p.add_argument("--term-max-overhang", type=int, default=50_000)
    p.add_argument("--term-max-overlap", type=int, default=50_000)
    p.add_argument("--anchor-bp", type=int, default=500)
    p.add_argument("--max-patch", type=int, default=100_000)
    p.add_argument("--min-reads", type=int, default=2)
    p.set_defaults(run=collect)
    p = sub.add_parser("fill")
    for name in ("fasta", "evidence", "out", "audit"):
        p.add_argument(name)
    p.add_argument("--terminal-evidence", default="", help="Optional terminal bridge evidence TSV from collect")
    p.add_argument("--terminal-audit", default="", help="Optional output audit TSV for applied terminal bridges")
    p.add_argument("--reads", action="append", nargs=2, required=True, metavar=("TECH", "FASTQ"))
    p.add_argument("--agp")
    p.add_argument("--contig-gfa")
    p.add_argument("--utg-gfa")
    p.add_argument("--utg-fasta")
    p.add_argument("--minimap2", default="minimap2")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--abpoa", type=str)
    p.add_argument("--min-reads", type=int, default=2)
    p.add_argument("--donor-fasta", action="append", default=[])
    p.add_argument("--donor-min-identity", type=float, default=0.99)
    p.add_argument("--donor-min-flank", type=int, default=40000)
    p.add_argument("--donor-max-patch", type=int, default=500000)
    p.add_argument("--sunk", default="", help="Optional genome-wide unique k-mer BED to prevent trimming unique sequence")
    p.set_defaults(run=fill)
    p = sub.add_parser("select-polish")
    for name in ("before", "after", "out", "audit"):
        p.add_argument(name)
    p.add_argument("--qv", action="append", nargs=3, required=True, metavar=("K", "BEFORE", "AFTER"))
    p.set_defaults(run=select_polish)
    p = sub.add_parser("gap-windows")
    for k in ("fasta", "out_fasta", "out_bed"):
        p.add_argument(k)
    p.add_argument("--pad", type=int, default=120000)
    p.add_argument("--terminal", action="store_true")
    p.set_defaults(run=gap_windows)
    p = sub.add_parser("lift-window-paf")
    for k in ("in_paf", "target_fasta", "out_paf"):
        p.add_argument(k)
    p.set_defaults(run=lift_window_paf)
    p = sub.add_parser("verify-patches")
    for name in ("original", "filled", "audit", "terminal_audit", "bam", "out", "depth_audit"):
        p.add_argument(name)
    p.add_argument("--hifi-bins", required=True)
    p.add_argument("--ont-dir", required=True)
    p.set_defaults(run=verify_patches)
    args = parser.parse_args()
    args.run(args)


if __name__ == "__main__":
    main()
