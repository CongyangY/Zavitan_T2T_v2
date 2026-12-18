#!/usr/bin/env python3
"""Stage 04 v5 Deep Gap-Closure Engine for Zavitan_T2T_v2:
Builds directly on Stage 04 v4 (inheriting & byte-verifying all high-confidence v4 closures)
while keeping 100% coordinate compatibility with `03_scaffold/primary/primary.scaffolded.fa`
for downstream `mosdepth` 1kb HiFi depth verification (`verify-patches`).

Adds 4 orthogonal deep gap-closure tiers (strictly zero Verkko, zero quarTeT):
  - Tier 5a: Option A (3 complementary Zavitan pure-hifiasm assemblies: WEW_hifi_ont, WEW.hic, WEW_hifi),
             screened against wheat_organelle_refs.fa and SUNk single-copy preservation; closes unfilled
             gaps AND upgrades low-accuracy tier3c short CIGAR tandem shortcuts.
  - Tier 5b: Unpruned raw unitig graph (`Zavitan_v2.hic.r_utg.gfa`) multi-hop path walk (up to 18 hops),
             organelle-screened and SUNk-guarded.
  - Tier 5c: 2-Hop unplaced-contig internal gap embedding (`Flank_L <-> ONT/HiFi <-> unplaced <-> ONT/HiFi <-> Flank_R`)
             with gapless junction resolution (exact/dovetail overlap or anchored abpoa).
  - Tier 5d: (1) Genome-wide MAPQ>=30 chimeric contig-tip trimming + POA (verified by <=1 continuous HiFi read
             crossing the mis-extended contig tip), and
             (2) Per-gap local ONT UL + HiFi mini-assembly (`Flye --nano-hq`) offloaded in parallel to Server 51.
"""
import argparse
import concurrent.futures
import itertools
import json
import os
import re
import shutil
import subprocess
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

from rye_stage_io import Bed, Fasta, Paf, assembly_chromosomes, read_paf, read_table, reverse_complement
from rye_stage_io import write_fasta, write_table
from stage4_local_gapfill_v4 import (
    LEFT_TELO,
    RIGHT_TELO,
    align_local,
    consensus,
    edit_events,
    exact_suffix_prefix_overlap,
    flip_strand,
    gap_intervals,
    graph_edges,
    is_low_complexity,
    n_runs,
    oriented_fetch,
    oriented_tip,
    pick_dominant_side,
    project_anchored_slices,
    projection,
    select_terminal_chains,
    selected_segments,
    supported_anchor,
    trim_preserves_sunk,
)


def read_simple_fasta(fasta_path):
    """Read small patch FASTA into {record_id: sequence_str}, cleanly supporting 0-bp empty records."""
    seqs = {}
    if not fasta_path or not Path(fasta_path).is_file():
        return seqs
    cur = None
    buf = []
    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf)
                cur = line[1:].split()[0]
                buf = []
            elif cur is not None:
                s = line.strip().upper()
                if s:
                    buf.append(s)
    if cur is not None:
        seqs[cur] = "".join(buf)
    return seqs


def screen_organelle_ids(fasta_path, organelle_ref, minimap2, threads=16, max_org_frac=0.50):
    """Return set of sequence IDs in `fasta_path` whose >=94%-identity alignment to organelle_ref covers >=50%."""
    if not organelle_ref or not Path(organelle_ref).is_file() or not Path(fasta_path).is_file():
        return set()
    if Path(fasta_path).stat().st_size == 0:
        return set()
    paf_out = str(fasta_path) + ".org_screen.paf"
    with open(paf_out, "w") as out:
        subprocess.run(
            [minimap2, "-x", "asm10", "-c", "-t", str(threads), str(organelle_ref), str(fasta_path)],
            stdout=out, stderr=subprocess.DEVNULL, check=True,
        )
    intervals = defaultdict(list)
    qlen_map = {}
    for h in read_paf(paf_out):
        qlen_map[h.query] = h.qlen
        if h.identity >= 0.94 and (h.qend - h.qstart) >= 500:
            intervals[h.query].append((h.qstart, h.qend))
    try:
        os.remove(paf_out)
    except OSError:
        pass
    flagged = set()
    for q, ivs in intervals.items():
        ql = qlen_map.get(q, 0)
        if ql <= 0:
            continue
        ivs.sort()
        cov = 0
        cs, ce = ivs[0]
        for s, e in ivs[1:]:
            if s <= ce:
                ce = max(ce, e)
            else:
                cov += ce - cs
                cs, ce = s, e
        cov += ce - cs
        if (cov / ql) >= max_org_frac:
            flagged.add(q)
    return flagged


def load_v4_closures(original, v4_filled, v4_audit_path, v4_term_audit_path):
    """Recover exact (patch, lt, rt, status, support, ont_n, hifi_n) from v4 FASTA + audit TSV in <1s."""
    gaprows = list(read_table(v4_audit_path))
    termrows = list(read_table(v4_term_audit_path)) if v4_term_audit_path and Path(v4_term_audit_path).is_file() else []
    events = edit_events(original, gaprows, termrows)

    filled_idx_by_chr = defaultdict(list)
    for r in gaprows:
        if r["patch_bp"] != "":
            filled_idx_by_chr[r["seq"]].append(r)

    closures = {}
    meta_counts = {}
    for r in gaprows:
        key = (r["seq"], int(r["start"]), int(r["end"]))
        ont_n = int(r.get("ont_reads") or 0)
        hifi_n = int(r.get("hifi_reads") or 0)
        sup = int(r.get("support") or 0)
        meta_counts[key] = (ont_n, hifi_n)
        if r["patch_bp"] == "":
            closures[key] = (None, 0, 0, r["status"], sup)

    for c, edits in events.items():
        gap_edits = [e for e in edits if e[2] == "gap"]
        f_rows = filled_idx_by_chr[c]
        if len(gap_edits) != len(f_rows):
            raise ValueError(f"Mismatch between edit_events ({len(gap_edits)}) and audit ({len(f_rows)}) on {c}")
        for (x, y, _, _, _, a_eff, b_eff, *_), r in zip(gap_edits, f_rows):
            a, b = int(r["start"]), int(r["end"])
            lt = int(r.get("left_trimmed_bp") or 0)
            rt = int(r.get("trimmed_bp") or 0)
            if a - lt != a_eff or b + rt != b_eff:
                raise ValueError(f"Coordinate mismatch on {c}:{a}-{b}")
            patch = v4_filled.fetch(c, x, y)
            if "N" in patch:
                raise ValueError(f"Unexpected N in inherited v4 patch at {c}:{a}-{b}")
            # Sanity-verify 40bp boundary context against original scaffold
            if x >= 40 and a_eff >= 40:
                if v4_filled.fetch(c, x - 40, x) != original.fetch(c, a_eff - 40, a_eff):
                    raise ValueError(f"Left boundary context mismatch on {c}:{a}-{b}")
            closures[c, a, b] = (patch, lt, rt, r["status"], int(r.get("support") or 0))
    return closures, meta_counts, termrows


def run_tier5a_option_a(original, sunk, closures, probe_tsv, patches_fa_path, organelle_ref, minimap2, threads):
    """Apply Option A (3 pure-hifiasm assemblies ONLY) to unfilled gaps and short tier3c shortcuts."""
    org_bad = screen_organelle_ids(patches_fa_path, organelle_ref, minimap2, threads=threads)
    patch_seqs = read_simple_fasta(patches_fa_path)
    by_gap = defaultdict(list)

    for r in read_table(probe_tsv):
        src = r["source"]
        if not src.startswith("OptionA_"):
            # Strictly never read or apply DIAG_ONLY_verkko2025
            continue
        gid = r["gid"]
        rec_id = f"{src}__{gid}"
        if rec_id in org_bad or rec_id not in patch_seqs:
            continue
        chrom, a_s, b_s = gid.split("__")
        key = (chrom, int(a_s), int(b_s))
        if key not in closures:
            continue
        x, y = int(r["x"]), int(r["y"])
        lt, rt = int(r["lt"]), int(r["rt"])
        ident = float(r["min_ident"])
        seq_piece = patch_seqs[rec_id]
        if y >= x:
            patch, lt_eff, rt_eff = seq_piece, lt, rt
        else:
            ov = x - y
            b_pos = key[2] + rt
            if b_pos + ov > original.records[chrom][0]:
                continue
            ref_right = original.fetch(chrom, b_pos, b_pos + ov)
            if len(seq_piece) != ov or sum(c1 == c2 for c1, c2 in zip(ref_right, seq_piece)) < 0.985 * ov:
                continue
            patch, lt_eff, rt_eff = "", lt, rt + ov

        if not re.fullmatch(r"[ACGT]*", patch):
            continue
        if patch and is_low_complexity(patch):
            continue
        if patch == "" and lt_eff > 500 and sunk is not None:
            if sunk.overlap(chrom, max(0, key[1] - lt_eff), key[1]) > max(1200, int(0.15 * lt_eff)):
                continue
        elif not trim_preserves_sunk(sunk, original, chrom, key[1], key[2], lt_eff, rt_eff, patch):
            continue
        net = len(patch) - lt_eff - rt_eff
        by_gap[key].append((src, ident, net, patch, lt_eff, rt_eff))

    applied_new = 0
    upgraded_t3c = 0
    for key, cands in sorted(by_gap.items()):
        cur_patch, cur_lt, cur_rt, cur_status, _ = closures[key]
        is_unfilled = (cur_patch is None)
        is_short_t3c = (cur_status == "tier3c_direct_cigar_poa" and cur_patch is not None and len(cur_patch) <= 500)
        if not (is_unfilled or is_short_t3c):
            continue

        # Cluster Option A candidates by net edit length
        clusters = []
        for item in sorted(cands, key=lambda z: z[2]):
            placed = False
            for cl in clusters:
                med_n = median(x[2] for x in cl)
                if abs(item[2] - med_n) <= max(1000, int(0.08 * abs(med_n))):
                    cl.append(item)
                    placed = True
                    break
            if not placed:
                clusters.append([item])

        clusters.sort(
            key=lambda cl: (
                len({x[0] for x in cl}),
                any(x[0] == "OptionA_hifi_ont" for x in cl),
                max(x[1] for x in cl),
            ),
            reverse=True,
        )
        best_cl = clusters[0]
        n_src = len({x[0] for x in best_cl})
        # Pick highest-identity (and smallest trim) representative in winning cluster
        best_cl.sort(key=lambda x: (round(x[1], 4), -(x[4] + x[5]), x[0] == "OptionA_hifi_ont"), reverse=True)
        win_src, win_id, win_net, win_patch, win_lt, win_rt = best_cl[0]

        if is_unfilled:
            if n_src >= 2 or win_id >= 0.992:
                closures[key] = (win_patch, win_lt, win_rt, f"tier5a_optionA_hifiasm_{n_src}src", n_src)
                applied_new += 1
        elif is_short_t3c:
            if n_src >= 2 and len(win_patch) >= 2_000 and win_id >= 0.993:
                closures[key] = (win_patch, win_lt, win_rt, f"tier5a_optionA_upgrade_t3c_{n_src}src", n_src)
                upgraded_t3c += 1

    print(f"[Tier 5a Option A] Newly closed unfilled gaps = {applied_new}, upgraded short tier3c = {upgraded_t3c}", flush=True)
    return applied_new, upgraded_t3c


def prepare_rutg_fasta(rutg_gfa, out_fa):
    """Extract S-records from hifiasm raw unitig GFA into an indexed FASTA if not yet present."""
    if Path(out_fa).is_file() and Path(out_fa).stat().st_size > 100_000_000:
        return
    tmp_fa = str(out_fa) + ".tmp"
    cnt = 0
    with open(rutg_gfa) as inp, open(tmp_fa, "w") as out:
        for line in inp:
            if line.startswith("S\t"):
                parts = line.rstrip("\n").split("\t")
                name, seq = parts[1], parts[2]
                if seq != "*" and seq:
                    write_fasta(out, name, [seq])
                    cnt += 1
    os.replace(tmp_fa, out_fa)
    print(f"[Tier 5b r_utg] Extracted {cnt} raw unitigs to {out_fa}", flush=True)


def run_tier5b_raw_rutg(original, sunk, closures, rutg_gfa, rutg_fa, organelle_ref, minimap2, threads, folder):
    """Multi-hop walk on unpruned Zavitan_v2.hic.r_utg.gfa across remaining unfilled gaps."""
    pending = [k for k, v in sorted(closures.items()) if v[0] is None]
    if not pending or not Path(rutg_gfa).is_file():
        return 0
    prepare_rutg_fasta(rutg_gfa, rutg_fa)

    queries = Path(folder) / "rutg_flanks.fa"
    width = 45_000
    with queries.open("w") as f:
        for i, (seq, a, b) in enumerate(pending):
            for side, lo, hi in [("L", max(0, a - width), a), ("R", b, min(original.records[seq][0], b + width))]:
                write_fasta(f, f"{i}{side}", original.chunks(seq, lo, hi))
    paf_path = Path(folder) / "rutg_flanks.paf"
    with paf_path.open("w") as out:
        subprocess.run(
            [minimap2, "-x", "asm5", "-c", "-N", "60", "-I", "16G", "-t", str(threads), str(rutg_fa), str(queries)],
            stdout=out, stderr=subprocess.DEVNULL, check=True,
        )

    anchors = defaultdict(set)
    for h in read_paf(paf_path):
        key, side = pending[int(h.query[:-1])], h.query[-1]
        pos = (h.end if side == "L" else h.start) if h.strand == "+" else ((h.tlen - h.start) if side == "L" else (h.tlen - h.end))
        clip = (h.qlen - h.qend) if side == "L" else h.qstart
        if h.identity >= 0.990 and (h.qend - h.qstart) >= 8_000 and clip <= 30_000 and 0 <= pos <= h.tlen:
            anchors[key, side].add(((h.target, h.strand), pos, clip))

    graph = defaultdict(list)
    for (u, v), n in graph_edges(rutg_gfa).items():
        graph[u].append((v, n))
    utg = Fasta(rutg_fa)

    cand_patches = {}
    cand_fa = Path(folder) / "rutg_cand_patches.fa"
    with cand_fa.open("w") as cf:
        for idx, key in enumerate(pending):
            left, right = anchors[key, "L"], anchors[key, "R"]
            if not (0 < len(left) <= 10 and 0 < len(right) <= 10):
                continue
            found = {}
            stack = [(u, a, lt, "", (u,)) for u, a, lt in left]
            steps = 0
            while stack and len(found) < 3 and steps < 4000:
                steps += 1
                u, a, lt, seq_acc, path = stack.pop()
                for dst, b, rt in right:
                    if dst == u and a <= b and len(seq_acc) + b - a <= 300_000:
                        cand_seq = seq_acc + oriented_fetch(utg, u, a, b)
                        if re.fullmatch(r"[ACGT]*", cand_seq) and not (cand_seq and is_low_complexity(cand_seq)):
                            found[cand_seq, lt, rt] = len(path)
                size = utg.records[u[0]][0]
                if len(path) > 18 or len(seq_acc) + size - a > 300_000:
                    continue
                prefix = seq_acc + oriented_fetch(utg, u, a, size)
                for v, n in graph[u]:
                    if v not in path and v[0] in utg.records and 0 < n < min(size, utg.records[v[0]][0]):
                        if oriented_fetch(utg, u, size - n, size) == oriented_fetch(utg, v, 0, n):
                            stack.append((v, n, lt, prefix, path + (v,)))
            if len(found) == 1:
                ((patch, lt, rt), hops), = found.items()
                if trim_preserves_sunk(sunk, original, key[0], key[1], key[2], lt, rt, patch):
                    cid = f"rutg_{idx}"
                    cand_patches[cid] = (key, patch, lt, rt, hops)
                    if patch:
                        write_fasta(cf, cid, [patch])

    org_bad = screen_organelle_ids(cand_fa, organelle_ref, minimap2, threads=threads)
    closed_cnt = 0
    for cid, (key, patch, lt, rt, hops) in cand_patches.items():
        if cid in org_bad:
            continue
        closures[key] = (patch, lt, rt, f"tier5b_raw_rutg_{hops}hop", 1)
        closed_cnt += 1
    print(f"[Tier 5b r_utg] Newly closed unfilled gaps via raw r_utg graph = {closed_cnt}", flush=True)
    return closed_cnt


def cmd_tier5ab(args):
    original = Fasta(args.original)
    v4_filled = Fasta(args.v4_filled)
    sunk = Bed(args.sunk) if args.sunk and Path(args.sunk).is_file() else None
    closures, meta_counts, termrows = load_v4_closures(original, v4_filled, args.v4_audit, args.v4_term_audit)
    init_closed = sum(1 for v in closures.values() if v[0] is not None)
    print(f"[v5-5ab] Loaded & byte-verified {init_closed} / {len(closures)} v4 closures.", flush=True)

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out_dir) as folder:
        run_tier5a_option_a(
            original, sunk, closures, args.probe_tsv, args.option_a_fa,
            args.organelle_ref, args.minimap2, args.threads,
        )
        run_tier5b_raw_rutg(
            original, sunk, closures, args.rutg_gfa, str(out_dir / "_rutg.tmp.fa"),
            args.organelle_ref, args.minimap2, args.threads, folder,
        )

    after_closed = sum(1 for v in closures.values() if v[0] is not None)
    remaining = len(closures) - after_closed
    print(f"[v5-5ab] Total closed after Tier 5a+5b = {after_closed} / {len(closures)} (remaining = {remaining})", flush=True)

    serial = []
    for (seq, a, b), (patch, lt, rt, status, sup) in sorted(closures.items()):
        ont_n, hifi_n = meta_counts.get((seq, a, b), (0, 0))
        serial.append({
            "seq": seq, "start": a, "end": b, "patch": patch,
            "lt": lt, "rt": rt, "status": status, "support": sup,
            "ont_reads": ont_n, "hifi_reads": hifi_n,
        })
    with open(out_dir / "closures_after_5ab.json", "w") as jf:
        json.dump(serial, jf)


def stream_paf_by_query_NearPending(paf_path, pending_by_chr, pending_ends, free_unplaced, margin=140_000):
    """Fast streaming parser yielding (query_name, [Paf, ...]) ONLY when at least one alignment line
    hits within `margin` of a pending unfilled gap OR hits a free unplaced contig."""
    def relevant(lines):
        for line in lines:
            f = line.split("\t", 9)
            if len(f) < 9:
                continue
            t = f[5]
            if t in free_unplaced:
                return True
            if t in pending_by_chr:
                ts, te = int(f[7]), int(f[8])
                glist = pending_by_chr[t]
                idx = bisect_right(pending_ends[t], ts - (margin + 1))
                if idx < len(glist) and glist[idx][0] <= te + margin:
                    return True
        return False

    def parse(lines):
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
            tab = line.find("\t")
            if tab < 0:
                continue
            q = line[:tab]
            if q != cur_q:
                if buf and relevant(buf):
                    yield cur_q, parse(buf)
                cur_q = q
                buf = [line]
            else:
                buf.append(line)
        if buf and relevant(buf):
            yield cur_q, parse(buf)


def cmd_scan_paf(args):
    """Single streaming pass over hifi.paf + ont.paf for remaining unfilled gaps after Tier 5a+5b:
      1) Collects HiFi continuous depth across potential chimeric-tip breakpoints within 130kb of each pending gap;
      2) Collects Tier 5c 2-hop unplaced-contig internal gap links (Flank_L <-> u and u <-> Flank_R);
      3) Collects Tier 5d-1 genome-wide MAPQ>=30 wide-trim read bridges (up to 130kb tip trim);
      4) Collects Tier 5d-2 left- and right-overhanging ONT UL + HiFi read pools for per-gap local Flye assembly.
    """
    original = Fasta(args.original)
    sunk = Bed(args.sunk)
    out_dir = Path(args.out_dir)
    with open(out_dir / "closures_after_5ab.json") as jf:
        state = json.load(jf)

    term_rows = list(read_table(args.v4_term_evidence)) if args.v4_term_evidence and Path(args.v4_term_evidence).is_file() else []
    _, _, claimed_term_unplaced = select_terminal_chains(original, term_rows, 3) if term_rows else ({}, {}, set())
    chrom_set = set(assembly_chromosomes(original).values())
    free_unplaced = {u for u in original.records if u not in chrom_set and u not in claimed_term_unplaced}

    pending_by_chr = defaultdict(list)
    for item in state:
        if item["patch"] is None:
            pending_by_chr[item["seq"]].append((int(item["start"]), int(item["end"])))
    for c in pending_by_chr:
        pending_by_chr[c].sort()
    pending_ends = {c: [b for _, b in gs] for c, gs in pending_by_chr.items()}
    total_pending = sum(len(v) for v in pending_by_chr.values())
    print(f"[v5-scan] Scanning PAFs across {total_pending} pending gaps and {len(free_unplaced)} free unplaced contigs...", flush=True)

    # Track HiFi continuous coverage in 1kb bins across [a-130k, a] and [b, b+130k] to detect genuine chimeric tips
    hifi_cov_bins = defaultdict(Counter)  # (chrom, a, b, side) -> Counter(bin_idx_from_gap_in_kb)
    unplaced_links_L = defaultdict(list)  # (chrom, a, b, u, st_u) -> [(tech, qname, qstart, qend, r_strand, q_delta, ovh_flank, ovh_u)]
    unplaced_links_R = defaultdict(list)
    wide_trim_bridges = defaultdict(list)  # (chrom, a, b) -> [(tech, qname, qstart, qend, strand, delta, lc, rc, tip_L, tip_R)]
    overhang_pools = defaultdict(lambda: {"L": {}, "R": {}})  # (chrom, a, b) -> {"L": {(tech, qname): (qlen, span, ovh)}, "R": ...}

    for tech, paf_path in args.paf:
        is_hifi = (tech == "HiFi")
        min_id = 0.97 if is_hifi else 0.85
        print(f"[v5-scan] Streaming {tech}: {paf_path} ...", flush=True)
        for qname, mappings in stream_paf_by_query_NearPending(paf_path, pending_by_chr, pending_ends, free_unplaced):
            good = [
                h for h in mappings
                if h.target in original.records and h.identity >= min_id and h.tags.get("tp", "P") != "S"
            ]
            if not good:
                continue

            # 1) HiFi continuous coverage bins near pending gaps + overhanging read pool collection
            flank_hits = []
            unp_hits = []
            for h in good:
                if h.target in free_unplaced:
                    ulen = original.records[h.target][0]
                    min_u_span = min(10_000, max(3_500, int(0.55 * ulen)))
                    if h.mapq >= 15 and (h.end - h.start) >= min_u_span:
                        unp_hits.append(h)
                elif h.target in pending_by_chr:
                    glist = pending_by_chr[h.target]
                    idx = bisect_right(pending_ends[h.target], h.start - 140_001)
                    for a, b in itertools.islice(glist, idx, None):
                        if a > h.end + 140_000:
                            break
                        # Record HiFi continuous coverage in 1kb bins from gap edge (0..130)
                        if is_hifi and h.mapq >= 20 and (h.end - h.start) >= 5_000:
                            if h.start < a:
                                lo_b = max(0, (a - min(a, h.end)) // 1000)
                                hi_b = min(130, (a - max(a - 130_000, h.start)) // 1000)
                                for kb in range(lo_b + 1, hi_b):
                                    hifi_cov_bins[h.target, a, b, "L"][kb] += 1
                            if h.end > b:
                                lo_b = max(0, (max(b, h.start) - b) // 1000)
                                hi_b = min(130, (min(b + 130_000, h.end) - b) // 1000)
                                for kb in range(lo_b + 1, hi_b):
                                    hifi_cov_bins[h.target, a, b, "R"][kb] += 1

                        # Check left/right flank anchor for 2-hop unplaced & local Flye overhanging pool
                        if h.end <= a + 2_500 and h.end >= a - 45_000:
                            span_L = min(a, h.end) - max(a - 110_000, h.start)
                            if span_L >= (6_000 if is_hifi else 10_000) and (h.mapq >= 20 or supported_anchor(h, max(0, a - 110_000), min(a, h.end), sunk, 500)):
                                flank_hits.append(("L", (h.target, a, b), h))
                                r_ovh = (h.qlen - h.qend) if h.strand == "+" else h.qstart
                                if r_ovh >= (2_500 if is_hifi else 6_000):
                                    overhang_pools[h.target, a, b]["L"][tech, qname] = (h.qlen, span_L, r_ovh)
                        if h.start >= b - 2_500 and h.start <= b + 45_000:
                            span_R = min(b + 110_000, h.end) - max(b, h.start)
                            if span_R >= (6_000 if is_hifi else 10_000) and (h.mapq >= 20 or supported_anchor(h, max(b, h.start), min(original.records[h.target][0], b + 110_000), sunk, 500)):
                                flank_hits.append(("R", (h.target, a, b), h))
                                l_ovh = h.qstart if h.strand == "+" else (h.qlen - h.qend)
                                if l_ovh >= (2_500 if is_hifi else 6_000):
                                    overhang_pools[h.target, a, b]["R"][tech, qname] = (h.qlen, span_R, l_ovh)

            # 2) Tier 5c: Pair flank_hits with unp_hits on the same read
            if flank_hits and unp_hits:
                for side, gkey, hf in flank_hits:
                    chrom, a, b = gkey
                    for hu in unp_hits:
                        u = hu.target
                        ulen = original.records[u][0]
                        if side == "L":
                            # In chromosome '+' orientation: read proceeds Flank_L -> u
                            if hf.strand == "+":
                                q_delta = hu.qstart - hf.qend
                                st_u = hu.strand
                                ovh_f = max(0, a - hf.end)
                                ovh_u = hu.start if st_u == "+" else (ulen - hu.end)
                                qs = max(hf.qstart, min(hf.qend, hu.qstart) - 15_000)
                                qe = min(hu.qend, max(hf.qend, hu.qstart) + 15_000)
                                r_str = "+"
                            else:
                                q_delta = hf.qstart - hu.qend
                                st_u = flip_strand(hu.strand)
                                ovh_f = max(0, a - hf.end)
                                ovh_u = hu.start if st_u == "+" else (ulen - hu.end)
                                qs = max(hu.qstart, min(hu.qend, hf.qstart) - 15_000)
                                qe = min(hf.qend, max(hu.qend, hf.qstart) + 15_000)
                                r_str = "-"
                            if -45_000 <= q_delta <= 80_000 and ovh_f <= 45_000 and ovh_u <= 45_000:
                                unplaced_links_L[chrom, a, b, u, st_u].append(
                                    (tech, qname, qs, qe, r_str, q_delta, ovh_f, ovh_u)
                                )
                        else:
                            # In chromosome '+' orientation: read proceeds u -> Flank_R
                            if hf.strand == "+":
                                q_delta = hf.qstart - hu.qend
                                st_u = hu.strand
                                ovh_u = (ulen - hu.end) if st_u == "+" else hu.start
                                ovh_f = max(0, hf.start - b)
                                qs = max(hu.qstart, min(hu.qend, hf.qstart) - 15_000)
                                qe = min(hf.qend, max(hu.qend, hf.qstart) + 15_000)
                                r_str = "+"
                            else:
                                q_delta = hu.qstart - hf.qend
                                st_u = flip_strand(hu.strand)
                                ovh_u = (ulen - hu.end) if st_u == "+" else hu.start
                                ovh_f = max(0, hf.start - b)
                                qs = max(hf.qstart, min(hf.qend, hu.qstart) - 15_000)
                                qe = min(hu.qend, max(hf.qend, hu.qstart) + 15_000)
                                r_str = "-"
                            if -45_000 <= q_delta <= 80_000 and ovh_u <= 45_000 and ovh_f <= 45_000:
                                unplaced_links_R[chrom, a, b, u, st_u].append(
                                    (tech, qname, qs, qe, r_str, q_delta, ovh_u, ovh_f)
                                )

            # 3) Tier 5d-1: Genome-wide MAPQ>=30 wide-tip bridges (up to 130kb tip trim, without SUNk tip rejection)
            wide_anc = defaultdict(lambda: [[], []])
            for h in good:
                if h.target not in pending_by_chr or h.mapq < 30:
                    continue
                glist = pending_by_chr[h.target]
                idx = bisect_right(pending_ends[h.target], h.start - 130_001)
                for a, b in itertools.islice(glist, idx, None):
                    if a > h.end + 130_000:
                        break
                    for s_idx, cut in enumerate((a, b)):
                        lo, hi = (max(h.start, a - 150_000), min(a, h.end)) if s_idx == 0 else (max(b, h.start), min(h.end, b + 150_000))
                        sp = hi - lo
                        if sp < (12_000 if is_hifi else 18_000):
                            continue
                        if not supported_anchor(h, lo, hi, sunk, 800):
                            continue
                        edge = min(h.end, max(cut, h.start))
                        tip_d = abs(cut - edge)
                        if tip_d > 130_000:
                            continue
                        q = projection(h, edge, bool(s_idx))
                        outer = min(h.end, max(b, edge) + 18_000) if s_idx else max(h.start, min(a, edge) - 18_000)
                        pad = projection(h, outer, bool(s_idx))
                        if q is None or pad is None:
                            continue
                        oq_s, oq_e = h.oriented_query("+")
                        if s_idx == 0 and h.end > a:
                            oq_e = q
                        elif s_idx == 1 and h.start < b:
                            oq_s = q
                        wide_anc[h.target, a, b, h.strand, h.qlen][s_idx].append((sp, h.mapq, q, pad, oq_s, oq_e, tip_d))
            for (chrom, a, b, st, qlen), (lcands, rcands) in wide_anc.items():
                bl = pick_dominant_side(lcands)
                br = pick_dominant_side(rcands)
                if bl is None or br is None:
                    continue
                _, _, ql, la, l_oqs, l_oqe, tip_L = bl
                _, _, qr, ra, r_oqs, r_oqe, tip_R = br
                if r_oqe <= l_oqe + 1500 or l_oqs >= r_oqs - 1500:
                    continue
                delta = qr - ql
                if not -75_000 <= delta <= 160_000:
                    continue
                x, y = min(la, ra, ql, qr), max(la, ra, ql, qr)
                if st == "-":
                    x, y = qlen - y, qlen - x
                base_min = min(la, ra, ql, qr)
                wide_trim_bridges[chrom, a, b].append(
                    (tech, qname, x, y, st, delta, ql - base_min, qr - base_min, tip_L, tip_R)
                )

    needed_ids = {"HiFi": set(), "ONT": set()}

    # Filter & save Tier 5c 2-hop unplaced internal candidates (requiring both L and R support >= 2!)
    twohop_rows = []
    twohop_candidates = 0
    all_keys_5c = set(unplaced_links_L) & set(unplaced_links_R)
    for k5 in sorted(all_keys_5c):
        chrom, a, b, u, st_u = k5
        dedup_L = {r[1]: r for r in unplaced_links_L[k5]}
        dedup_R = {r[1]: r for r in unplaced_links_R[k5]}
        if len(dedup_L) >= 2 and len(dedup_R) >= 2:
            twohop_candidates += 1
            for r in dedup_L.values():
                twohop_rows.append((chrom, a, b, u, st_u, "L", *r))
                needed_ids[r[0]].add(r[1])
            for r in dedup_R.values():
                twohop_rows.append((chrom, a, b, u, st_u, "R", *r))
                needed_ids[r[0]].add(r[1])
    write_table(
        out_dir / "tier5c_unplaced_2hop.tsv",
        ("seq", "gap_start", "gap_end", "unplaced", "u_strand", "side",
         "tech", "read", "qstart", "qend", "read_strand", "q_delta", "ovh_left", "ovh_right"),
        twohop_rows,
    )

    # Filter & save Tier 5d-1 chimeric-tip candidates (requiring >=3 unanimous reads AND <=1 continuous HiFi read across trimmed tip!)
    chim_rows = []
    chim_gaps = 0
    for gkey, recs in sorted(wide_trim_bridges.items()):
        chrom, a, b = gkey
        dedup = {(r[0], r[1]): r for r in recs}
        if len(dedup) < 3:
            continue
        vals = list(dedup.values())
        med_tl = median(r[8] for r in vals)
        med_tr = median(r[9] for r in vals)
        med_d = median(r[5] for r in vals)
        coh = [
            r for r in vals
            if abs(r[8] - med_tl) <= 2_500 and abs(r[9] - med_tr) <= 2_500
            and abs(r[5] - med_d) <= max(2_500, 0.22 * abs(med_d))
        ]
        if len(coh) < 3:
            continue
        # Verify trimmed tip is either SUNk-free OR genuinely unsupported by continuous HiFi (<= 1 read at breakpoint!)
        ok_L = True
        if med_tl > 1_500 and sunk.overlap(chrom, max(0, a - int(med_tl)), a) > max(1200, int(0.15 * med_tl)):
            bp_kb = max(1, int(med_tl) // 1000)
            min_cov_L = min(hifi_cov_bins[chrom, a, b, "L"][kb] for kb in range(max(1, bp_kb - 1), min(130, bp_kb + 2)))
            ok_L = (min_cov_L <= 1)
        ok_R = True
        if med_tr > 1_500 and sunk.overlap(chrom, b, min(original.records[chrom][0], b + int(med_tr))) > max(1200, int(0.15 * med_tr)):
            bp_kb = max(1, int(med_tr) // 1000)
            min_cov_R = min(hifi_cov_bins[chrom, a, b, "R"][kb] for kb in range(max(1, bp_kb - 1), min(130, bp_kb + 2)))
            ok_R = (min_cov_R <= 1)
        if not (ok_L and ok_R):
            continue
        chim_gaps += 1
        for r in coh:
            chim_rows.append((chrom, a, b, *r))
            needed_ids[r[0]].add(r[1])
    write_table(
        out_dir / "tier5d_chimeric_tip.tsv",
        ("seq", "gap_start", "gap_end", "tech", "read", "qstart", "qend", "strand",
         "q_delta", "left_cut", "right_cut", "tip_L", "tip_R"),
        chim_rows,
    )

    # Filter & save Tier 5d-2 local Flye overhanging read pools (requiring >=3 L-overhanging AND >=3 R-overhanging reads)
    flye_pool_rows = []
    flye_gap_cnt = 0
    for gkey, sides in sorted(overhang_pools.items()):
        if len(sides["L"]) < 3 or len(sides["R"]) < 3:
            continue
        flye_gap_cnt += 1
        chrom, a, b = gkey
        # Cap at top 45 longest overhanging reads per side so local Flye stays crisp (~40-80x local depth)
        for side_lbl in ("L", "R"):
            ranked = sorted(sides[side_lbl].items(), key=lambda kv: (kv[1][2], kv[1][1]), reverse=True)[:45]
            for (tech, qname), (qlen, sp, ovh) in ranked:
                flye_pool_rows.append((chrom, a, b, side_lbl, tech, qname, qlen, sp, ovh))
                needed_ids[tech].add(qname)
    write_table(
        out_dir / "tier5d_flye_pools.tsv",
        ("seq", "gap_start", "gap_end", "side", "tech", "read", "qlen", "anchor_span", "overhang_bp"),
        flye_pool_rows,
    )

    for tech in ("HiFi", "ONT"):
        (out_dir / f"v5_needed.{tech}.ids").write_text("".join(f"{nm}\n" for nm in sorted(needed_ids[tech])))

    print(
        f"[v5-scan] Done! 2-hop unplaced candidates = {twohop_candidates}, "
        f"chimeric-tip gaps = {chim_gaps}, local-Flye pool gaps = {flye_gap_cnt} "
        f"(needed HiFi reads = {len(needed_ids['HiFi'])}, ONT reads = {len(needed_ids['ONT'])})",
        flush=True,
    )


def cmd_stage_flye_bundle(args):
    """Package per-gap overhanging FASTQ pools + 50kb left/right flanks into a compact directory for Server 51 Flye."""
    original = Fasta(args.original)
    out_dir = Path(args.out_dir)
    bundle_dir = out_dir / "flye_bundle"
    bundle_dir.mkdir(parents=True, exist_ok=True)

    pool_rows = list(read_table(out_dir / "tier5d_flye_pools.tsv"))
    if not pool_rows:
        print("[v5-bundle] No local-Flye candidate gaps.", flush=True)
        return

    reads_by_gap = defaultdict(set)
    need_reads = set()
    for r in pool_rows:
        gid = f"{r['seq']}__{r['gap_start']}__{r['gap_end']}"
        reads_by_gap[gid].add((r["tech"], r["read"]))
        need_reads.add((r["tech"], r["read"]))

    seq_store = {}
    for tech, fq_path in (("HiFi", args.hifi_fq), ("ONT", args.ont_fq)):
        if not Path(fq_path).is_file() or Path(fq_path).stat().st_size == 0:
            continue
        with open(fq_path) as f:
            while hdr := f.readline():
                seq = f.readline().rstrip("\n")
                plus = f.readline()
                qual = f.readline().rstrip("\n")
                rid = hdr[1:].split()[0]
                if (tech, rid) in need_reads:
                    seq_store[tech, rid] = (seq, qual)

    manifest = []
    for gid, rset in sorted(reads_by_gap.items()):
        chrom, a_s, b_s = gid.split("__")
        a, b = int(a_s), int(b_s)
        gdir = bundle_dir / gid
        gdir.mkdir(parents=True, exist_ok=True)
        wL = min(50_000, a)
        wR = min(50_000, original.records[chrom][0] - b)
        with open(gdir / "flanks.fa", "w") as ff:
            write_fasta(ff, "L", [original.fetch(chrom, a - wL, a)])
            write_fasta(ff, "R", [original.fetch(chrom, b, b + wR)])
        written = 0
        with open(gdir / "reads.fq", "w") as rf:
            for tech, rid in sorted(rset):
                if (tech, rid) in seq_store:
                    s, q = seq_store[tech, rid]
                    rf.write(f"@{tech}__{rid}\n{s}\n+\n{q}\n")
                    written += 1
        if written >= 6:
            manifest.append(gid)
    (bundle_dir / "manifest.txt").write_text("".join(f"{g}\n" for g in manifest))
    print(f"[v5-bundle] Packaged {len(manifest)} gap pools into {bundle_dir}", flush=True)


def _gfa_to_fasta(gfa_path, fa_path):
    cnt = 0
    with open(gfa_path) as inp, open(fa_path, "w") as out:
        for line in inp:
            if line.startswith("S\t"):
                p = line.rstrip("\n").split("\t")
                if len(p) >= 3 and p[2] != "*" and p[2]:
                    write_fasta(out, p[1], [p[2].upper()])
                    cnt += 1
    return cnt


def _racon_polish(draft_fa, reads_fq, out_fa, mm2_bin, racon_bin, threads, rounds=2):
    cur = draft_fa
    for r_idx in range(rounds):
        paf = draft_fa.parent / f"racon_{r_idx}.paf"
        nxt = out_fa if r_idx == rounds - 1 else (draft_fa.parent / f"racon_round_{r_idx}.fa")
        with paf.open("w") as out:
            subprocess.run(
                [mm2_bin, "-x", "map-ont", "-f", "100", "-t", str(threads), str(cur), str(reads_fq)],
                stdout=out, stderr=subprocess.DEVNULL, check=True, timeout=45,
            )
        if paf.stat().st_size == 0:
            return False
        with nxt.open("w") as out:
            res = subprocess.run(
                [racon_bin, "-t", str(threads), str(reads_fq), str(paf), str(cur)],
                stdout=out, stderr=subprocess.DEVNULL, timeout=45,
            )
        if res.returncode != 0 or nxt.stat().st_size == 0:
            return False
        cur = nxt
    return out_fa.is_file() and out_fa.stat().st_size > 0


def _verify_and_polish_real_tiling(flanks, lt, rt, patch, real_reads_fq, gdir, mm2_bin, racon_bin, threads):
    """Strict anti-chimera guard: embed (patch, lt, rt) between L and R flanks, verify that >=2 real
    unclipped long-read molecules continuously tile across junc_L, every 250bp of patch, and junc_R
    with >=2.5kb margin on both sides, and run 1 round of Racon polishing on the full stitched context."""
    l_seq = flanks["L"]
    r_seq = flanks["R"]
    if lt > len(l_seq) - 5_000 or rt > len(r_seq) - 5_000:
        return None
    l_keep = l_seq[:len(l_seq) - lt]
    r_keep = r_seq[rt:]
    ctx_seq = l_keep + patch + r_keep
    junc_L = len(l_keep)
    junc_R = junc_L + len(patch)
    ctx_len = len(ctx_seq)

    ctx_fa = gdir / "verify_ctx.fa"
    with ctx_fa.open("w") as cf:
        write_fasta(cf, "ctx", [ctx_seq])
    ctx_paf = gdir / "verify_ctx.paf"
    with ctx_paf.open("w") as out:
        subprocess.run(
            [mm2_bin, "-x", "map-ont", "-f", "100", "-c", "-t", str(threads), str(ctx_fa), str(real_reads_fq)],
            stdout=out, stderr=subprocess.DEVNULL, check=True, timeout=45,
        )

    margin = 2_500
    valid_spans = []
    seen_reads = {}
    for h in read_paf(ctx_paf):
        if h.strand != "+":
            # reads in reads_fq can be either strand! Check unclipped in oriented read coordinates
            oqs, oqe = h.qlen - h.qend, h.qlen - h.qstart
        else:
            oqs, oqe = h.qstart, h.qend
        aln = h.end - h.start
        de = float(h.tags.get("de", "0.20"))
        if aln < 8_000 or (h.identity < 0.80 and de > 0.145):
            continue
        # Reject reads that clip >1800bp inside the interior of ctx_seq (indicates structural disagreement!)
        left_clip_bad = (h.start > 2_000 and oqs > 1_800)
        right_clip_bad = (h.end < ctx_len - 2_000 and (h.qlen - oqe) > 1_800)
        if left_clip_bad or right_clip_bad:
            continue
        iv = (h.start + margin, h.end - margin)
        if iv[1] > iv[0]:
            prev = seen_reads.get(h.query)
            if prev is None or (iv[1] - iv[0]) > (prev[1] - prev[0]):
                seen_reads[h.query] = iv

    valid_spans = list(seen_reads.values())
    if len(valid_spans) < 2:
        return None

    check_lo = max(margin + 500, junc_L - 1_000)
    check_hi = min(ctx_len - margin - 500, junc_R + 1_000)
    if check_hi < check_lo:
        return None
    for pos in range(check_lo, check_hi + 1, 250):
        cov = sum(1 for s, e in valid_spans if s <= pos <= e)
        if cov < 2:
            return None

    # Count single unbroken molecules spanning from <= junc_L - 2500 all the way to >= junc_R + 2500
    n_single_span = sum(1 for s, e in valid_spans if s <= junc_L and e >= junc_R)
    if patch and is_low_complexity(patch):
        if not (n_single_span >= 2 or (n_single_span == 1 and len(patch) >= 45_000)):
            return None

    # Polish full context with real reads via Racon, then re-extract exact patch between L[-8kb:] and R[:8kb]
    pol_fa = gdir / "verify_ctx.pol.fa"
    if patch and racon_bin and _racon_polish(ctx_fa, real_reads_fq, pol_fa, mm2_bin, racon_bin, threads, rounds=1):
        pol_seqs = read_simple_fasta(pol_fa)
        pol_ctx = pol_seqs.get("ctx", "")
        if pol_ctx:
            anc_fa = gdir / "verify_anc.fa"
            with anc_fa.open("w") as af:
                write_fasta(af, "LA", [l_keep[-min(12_000, len(l_keep)):]])
                write_fasta(af, "RA", [r_keep[:min(12_000, len(r_keep))]])
            anc_paf = gdir / "verify_anc.paf"
            with anc_paf.open("w") as out:
                subprocess.run(
                    [mm2_bin, "-x", "asm20", "-c", "-t", str(threads), str(pol_fa), str(anc_fa)],
                    stdout=out, stderr=subprocess.DEVNULL, check=True, timeout=30,
                )
            la_end = ra_start = None
            for h in read_paf(anc_paf):
                if h.strand == "+" and (h.qend - h.qstart) >= 6_000 and h.identity >= 0.94:
                    if h.query == "LA" and (h.qlen - h.qend) <= 50:
                        if la_end is None or h.end < la_end:
                            la_end = h.end
                    elif h.query == "RA" and h.qstart <= 50:
                        if ra_start is None or h.start > ra_start:
                            ra_start = h.start
            if la_end is not None and ra_start is not None and 0 <= ra_start - la_end <= 260_000:
                pol_patch = pol_ctx[la_end:ra_start]
                if re.fullmatch(r"[ACGT]*", pol_patch):
                    if not (pol_patch and is_low_complexity(pol_patch)) or n_single_span >= 2 or (n_single_span == 1 and len(pol_patch) >= 45_000):
                        return pol_patch
    return patch


def _try_contig_bridge(asm_fa, flanks_fa, flanks_dict, real_reads_fq, gdir, mm2_bin, racon_bin, threads_per_job):
    if not asm_fa.is_file() or asm_fa.stat().st_size == 0:
        return None
    paf_path = gdir / "bridge.paf"
    with paf_path.open("w") as out:
        subprocess.run(
            [mm2_bin, "-x", "asm20", "-c", "-N", "20", "-t", str(min(4, threads_per_job)), str(asm_fa), str(flanks_fa)],
            stdout=out, stderr=subprocess.DEVNULL, check=True, timeout=30,
        )
    by_ctg = defaultdict(lambda: {"L": [], "R": []})
    for h in read_paf(paf_path):
        aln = h.qend - h.qstart
        de = float(h.tags.get("de", "0.20"))
        if (h.identity < 0.930 and de > 0.065) or aln < 7_500:
            continue
        side = h.query
        clip = (h.qlen - h.qend) if side == "L" else h.qstart
        if clip > 30_000:
            continue
        ots, ote = (h.start, h.end) if h.strand == "+" else (h.tlen - h.end, h.tlen - h.start)
        pos = ote if side == "L" else ots
        by_ctg[h.target, h.strand][side].append((pos, clip, h.identity, aln, h.tlen))

    cands = []
    for (ctg, st), sides in by_ctg.items():
        if not sides["L"] or not sides["R"]:
            continue
        for x, lt, lid, la, tl in sides["L"]:
            for y, rt, rid, ra, _ in sides["R"]:
                net = y - x - lt - rt
                if -35_000 <= net <= 260_000:
                    sc = (round(min(lid, rid), 4), min(la, ra) - (lt + rt))
                    cands.append((sc, ctg, st, x, y, lt, rt, tl))
    if not cands:
        return None
    cands.sort(key=lambda z: z[0], reverse=True)
    ctg_seqs = read_simple_fasta(asm_fa)
    for sc, ctg, st, x, y, lt, rt, tl in cands[:4]:
        raw = ctg_seqs.get(ctg, "")
        if not raw:
            continue
        lo, hi = min(x, y), max(x, y)
        sub = raw[lo:hi] if st == "+" else reverse_complement(raw[tl - hi:tl - lo])
        if not re.fullmatch(r"[ACGT]*", sub):
            continue
        if y < x:
            ov = x - y
            if rt + ov > len(flanks_dict["R"]):
                continue
            verified = _verify_and_polish_real_tiling(flanks_dict, lt, rt + ov, "", real_reads_fq, gdir, mm2_bin, racon_bin, min(4, threads_per_job))
            if verified is not None:
                return (ctg, st, x, y, lt, rt, y - x, sc[0], sub)
        else:
            verified = _verify_and_polish_real_tiling(flanks_dict, lt, rt, sub, real_reads_fq, gdir, mm2_bin, racon_bin, min(4, threads_per_job))
            if verified is not None:
                return (ctg, "+", 0, len(verified), lt, rt, len(verified), sc[0], verified)
    return None


def _try_miniasm_racon(gdir, input_fq, real_reads_fq, flanks_fa, flanks_dict, mm2_bin, miniasm_bin, racon_bin, threads_per_job, tag):
    t_loc = min(4, threads_per_job)
    ava_paf = gdir / f"ava_{tag}.paf"
    gfa_out = gdir / f"utg_{tag}.gfa"
    raw_utg = gdir / f"utg_{tag}.raw.fa"
    pol_utg = gdir / f"utg_{tag}.pol.fa"
    if pol_utg.is_file() and pol_utg.stat().st_size > 0:
        return _try_contig_bridge(pol_utg, flanks_fa, flanks_dict, real_reads_fq, gdir, mm2_bin, racon_bin, t_loc)
    with ava_paf.open("w") as out:
        subprocess.run(
            [mm2_bin, "-x", "ava-ont", "-f", "100", "-t", str(t_loc), str(input_fq), str(input_fq)],
            stdout=out, stderr=subprocess.DEVNULL, check=True, timeout=45,
        )
    if ava_paf.stat().st_size == 0:
        return None
    with gfa_out.open("w") as out:
        subprocess.run(
            [miniasm_bin, "-s", "3000", "-c", "2", "-e", "1", "-f", str(input_fq), str(ava_paf)],
            stdout=out, stderr=subprocess.DEVNULL, check=True, timeout=30,
        )
    if _gfa_to_fasta(gfa_out, raw_utg) == 0:
        return None
    target_fa = pol_utg if _racon_polish(raw_utg, input_fq, pol_utg, mm2_bin, racon_bin, t_loc, rounds=2) else raw_utg
    return _try_contig_bridge(target_fa, flanks_fa, flanks_dict, real_reads_fq, gdir, mm2_bin, racon_bin, t_loc)


def _try_ul_twohop_relay(gdir, reads_fq, flanks_fa, flanks, mm2_bin, racon_bin, threads_per_job):
    """Stage B: R9-calibrated 2-read UL dovetail relay (`--ul-rate 0.1`), requiring >=2 distinct L reads
    AND >=2 distinct R reads agreeing within <=8% on total span, PLUS >=2x end-to-end real-read tiling verification."""
    wL, wR = len(flanks["L"]), len(flanks["R"])
    reads = {}
    with open(reads_fq) as f:
        while hdr := f.readline():
            s = f.readline().strip().upper()
            f.readline()
            f.readline()
            reads[hdr[1:].split()[0]] = s
    if len(reads) < 4:
        return None

    t_loc = min(4, threads_per_job)
    paf_flank = gdir / "relay_flanks.paf"
    with paf_flank.open("w") as out:
        subprocess.run(
            [mm2_bin, "-x", "map-ont", "-f", "100", "-c", "-t", str(t_loc), str(flanks_fa), str(reads_fq)],
            stdout=out, stderr=subprocess.DEVNULL, check=True, timeout=45,
        )
    best_L = {}
    best_R = {}
    for h in read_paf(paf_flank):
        aln = h.end - h.start
        de = float(h.tags.get("de", "0.20"))
        if aln < 7_500 or (h.identity < 0.80 and de > 0.145) or h.query not in reads:
            continue
        rseq = reads[h.query]
        oseq = rseq if h.strand == "+" else reverse_complement(rseq)
        oqs, oqe = h.oriented_query("+")
        if h.target == "L":
            lt_i = wL - h.end
            tail = oseq[oqe:]
            if lt_i <= 22_000 and len(tail) >= 5_000:
                sc = h.matches - lt_i + len(tail) // 4
                if h.query not in best_L or sc > best_L[h.query][0]:
                    best_L[h.query] = (sc, lt_i, tail)
        elif h.target == "R":
            rt_j = h.start
            head = oseq[:oqs]
            if rt_j <= 22_000 and len(head) >= 5_000:
                sc = h.matches - rt_j + len(head) // 4
                if h.query not in best_R or sc > best_R[h.query][0]:
                    best_R[h.query] = (sc, rt_j, head)

    if len(best_L) < 2 or len(best_R) < 2:
        return None
    l_fa = gdir / "relay_L.fa"
    r_fa = gdir / "relay_R.fa"
    with l_fa.open("w") as lf:
        for q, (_, _, tail) in best_L.items():
            write_fasta(lf, q, [tail])
    with r_fa.open("w") as rf:
        for q, (_, _, head) in best_R.items():
            write_fasta(rf, q, [head])
    paf_ov = gdir / "relay_ov.paf"
    with paf_ov.open("w") as out:
        subprocess.run(
            [mm2_bin, "-x", "ava-ont", "-f", "100", "-c", "-t", str(t_loc), str(l_fa), str(r_fa)],
            stdout=out, stderr=subprocess.DEVNULL, check=True, timeout=45,
        )
    pairs = []
    for h in read_paf(paf_ov):
        if h.strand != "+" or h.target == h.query:
            continue
        if h.target not in best_L or h.query not in best_R:
            continue
        tail_ovh = h.tlen - h.end
        head_ovh = h.qstart
        ov_len = h.qend - h.qstart
        de = float(h.tags.get("de", "0.25"))
        if tail_ovh > 1_500 or head_ovh > 1_500 or ov_len < 5_500 or (h.identity < 0.77 and de > 0.145):
            continue
        _, lt_i, tail_s = best_L[h.target]
        _, rt_j, head_s = best_R[h.query]
        ov_seq = head_s[h.qstart:h.qend]
        if is_low_complexity(ov_seq):
            continue
        stitched = tail_s[:h.start] + head_s[h.qstart:]
        if not stitched or len(stitched) > 260_000 or is_low_complexity(stitched) or not re.fullmatch(r"[ACGT]+", stitched):
            continue
        net = len(stitched) - lt_i - rt_j
        if net < -20_000 or net > 250_000:
            continue
        pairs.append((net, 1.0 - de if de < 0.25 else h.identity, ov_len - (tail_ovh + head_ovh), h.target, h.query, lt_i, rt_j, stitched))

    if len(pairs) < 2:
        return None
    pairs.sort(key=lambda z: z[0])
    clusters = []
    for p in pairs:
        placed = False
        for cl in clusters:
            med_n = median(x[0] for x in cl)
            if abs(p[0] - med_n) <= max(2_000, int(0.08 * abs(med_n))):
                cl.append(p)
                placed = True
                break
        if not placed:
            clusters.append([p])

    valid_cl = [
        cl for cl in clusters
        if len({x[3] for x in cl}) >= 2 and len({x[4] for x in cl}) >= 2
    ]
    if not valid_cl:
        return None
    valid_cl.sort(key=lambda cl: (len({x[3] for x in cl}) + len({x[4] for x in cl}), max(x[2] for x in cl)), reverse=True)
    for win_cl in valid_cl[:2]:
        win_cl.sort(key=lambda x: (round(x[1], 3), x[2]), reverse=True)
        net, ident, _, l_id, r_id, lt_i, rt_j, stitched = win_cl[0]
        verified = _verify_and_polish_real_tiling(flanks, lt_i, rt_j, stitched, reads_fq, gdir, mm2_bin, racon_bin, t_loc)
        if verified is not None:
            return ("ul_relay_2hop", "+", 0, len(verified), lt_i, rt_j, len(verified), round(ident, 4), verified)
    return None


def _assemble_one_gap_51(job):
    gid, bundle_dir, flye_bin, mm2_bin, threads_per_job = job
    gdir = Path(bundle_dir) / gid
    reads_fq = gdir / "reads.fq"
    flanks_fa = gdir / "flanks.fa"
    flanks = read_simple_fasta(flanks_fa)
    if "L" not in flanks or "R" not in flanks:
        return None
    bin_dir = str(Path(mm2_bin).parent)
    miniasm_bin = shutil.which("miniasm") or f"{bin_dir}/miniasm"
    racon_bin = shutil.which("racon") or f"{bin_dir}/racon"

    try:
        # Stage A1: Pure read-only OLC miniasm + 2x racon + >=2x real-read continuous tiling verification
        res = _try_miniasm_racon(gdir, reads_fq, reads_fq, flanks_fa, flanks, mm2_bin, miniasm_bin, racon_bin, threads_per_job, "pure")
        if res is not None:
            return (gid, f"miniasm_pure:{res[0]}", *res[1:])

        # Stage A2: Flank-seeded OLC miniasm + 2x racon + strict >=2x real-read-only continuous tiling verification
        seeded_fq = gdir / "seeded_reads.fq"
        l_seed = flanks["L"][-min(32_000, len(flanks["L"])):]
        r_seed = flanks["R"][:min(32_000, len(flanks["R"]))]
        shutil.copyfile(reads_fq, seeded_fq)
        with seeded_fq.open("a") as sf:
            for k in range(3):
                sf.write(f"@SEED_L_{k}\n{l_seed}\n+\n{'I' * len(l_seed)}\n")
                sf.write(f"@SEED_R_{k}\n{r_seed}\n+\n{'I' * len(r_seed)}\n")
        res2 = _try_miniasm_racon(gdir, seeded_fq, reads_fq, flanks_fa, flanks, mm2_bin, miniasm_bin, racon_bin, threads_per_job, "seeded")
        try:
            seeded_fq.unlink()
        except OSError:
            pass
        if res2 is not None:
            return (gid, f"miniasm_seeded:{res2[0]}", *res2[1:])

        # Stage B: R9-calibrated 2-hop UL dovetail relay + racon + >=2x real-read continuous tiling verification
        res3 = _try_ul_twohop_relay(gdir, reads_fq, flanks_fa, flanks, mm2_bin, racon_bin, threads_per_job)
        if res3 is not None:
            return (gid, *res3)
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired):
        pass
    return None


def cmd_run_flye_batch(args):
    """Parallel per-gap Flye mini-assembly runner (designed for idle Server 51 with 128 threads)."""
    bundle_dir = Path(args.bundle_dir)
    manifest_file = bundle_dir / "manifest.txt"
    if not manifest_file.is_file():
        print("[v5-flye] No manifest.txt found.", flush=True)
        return
    gids = [x.strip() for x in manifest_file.read_text().splitlines() if x.strip()]
    workers = max(1, args.total_threads // args.threads_per_job)
    print(f"[v5-flye] Running {len(gids)} local Flye mini-assemblies ({workers} workers x {args.threads_per_job} threads)...", flush=True)

    jobs = [(g, str(bundle_dir), args.flye, args.minimap2, args.threads_per_job) for g in gids]
    bridged = []
    done_n = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
        for res in ex.map(_assemble_one_gap_51, jobs):
            done_n += 1
            if res is not None:
                bridged.append(res)
                print(f"  [v5-flye {done_n}/{len(gids)}] BRIDGED {res[0]}: span={res[7]}bp, lt={res[5]}, rt={res[6]}, id={res[8]}", flush=True)
            elif done_n % 15 == 0 or done_n == len(gids):
                print(f"  [v5-flye {done_n}/{len(gids)}] progress (bridged so far = {len(bridged)})", flush=True)

    out_tsv = bundle_dir / "flye_bridges.tsv"
    out_fa = bundle_dir / "flye_bridges.fa"
    tsv_rows = []
    with out_fa.open("w") as ff:
        for gid, ctg, st, x, y, lt, rt, span, ident, sub in bridged:
            tsv_rows.append((gid, ctg, st, x, y, lt, rt, span, ident))
            write_fasta(ff, gid, [sub])
    write_table(out_tsv, ("gid", "contig", "strand", "x", "y", "lt", "rt", "span_bp", "min_ident"), tsv_rows)
    print(f"[v5-flye] Completed! Total Flye multi-read relay bridges = {len(bridged)} / {len(gids)}", flush=True)


def resolve_twohop_junction(left_tip, right_tip, bridge_rows, segs, args, folder):
    """Resolve one internal gap<->unplaced junction gaplessly (0 Ns); returns (sep, lt_trim, rt_trim, status) or None."""
    med_delta = median(int(r["q_delta"]) for r in bridge_rows)
    if med_delta < 500:
        ov = exact_suffix_prefix_overlap(left_tip, right_tip, min_ov=100)
        if ov > 0:
            return "", 0, ov, f"exact_ov_{ov}bp"

    if med_delta <= 6_000 and len(left_tip) >= 2000 and len(right_tip) >= 2000:
        cands = []
        for h in align_local(left_tip, {"right": right_tip}, args, folder, preset="asm20", extra_flags=("--secondary=yes", "-N", "20")):
            lt_ovh = len(left_tip) - h.end
            rt_ovh = h.qstart
            aln = h.qend - h.qstart
            if (h.strand == "+" and lt_ovh <= 15_000 and rt_ovh <= 15_000 and aln >= 500
                    and h.identity >= 0.975 and not is_low_complexity(right_tip[h.qstart:h.qend])
                    and abs(-(lt_ovh + h.qend) - med_delta) <= max(3500, 0.35 * max(abs(med_delta), lt_ovh + h.qend))):
                cands.append((h.matches - (lt_ovh + rt_ovh), lt_ovh, h.qend, aln))
        if cands:
            cands.sort(reverse=True)
            _, lt_ovh, rt_trim, aln = cands[0]
            return "", lt_ovh, rt_trim, f"dovetail_{aln}bp"

    if segs:
        group = [(t, rd, p, int(med_delta)) for t, rd, p in segs if p]
        proj = project_anchored_slices(left_tip, right_tip, group, args, folder)
        if proj is not None:
            LT, RT, sliced = proj
            if len(sliced) >= 2:
                med_t = median(len(p) for _, _, p in sliced)
                coh_t = [x for x in sliced if abs(len(x[2]) - med_t) <= max(900, 0.22 * med_t)]
                if len(coh_t) >= 2:
                    cons, _, _ = consensus(coh_t, args.abpoa, folder, min_reads=2, force_poa=True, len_tol=0.22)
                    if cons is not None and len(cons) <= 120_000 and "N" not in cons:
                        return cons, LT, RT, "anchored_poa"
    return None


def cmd_finalize(args):
    """Integrate Tier 5a+5b + Tier 5c (2-hop unplaced) + Tier 5d (chimeric-tip POA + Server 51 Flye bridges),
    enforce organelle + SUNk + non-overlapping guards, and write final primary.gapfilled.fa + audits."""
    original = Fasta(args.original)
    sunk = Bed(args.sunk) if args.sunk and Path(args.sunk).is_file() else None
    out_dir = Path(args.out_dir)

    with open(out_dir / "closures_after_5ab.json") as jf:
        state = json.load(jf)
    closures = {}
    meta_counts = {}
    for item in state:
        key = (item["seq"], int(item["start"]), int(item["end"]))
        closures[key] = (item["patch"], int(item["lt"]), int(item["rt"]), item["status"], int(item["support"]))
        meta_counts[key] = (int(item["ont_reads"]), int(item["hifi_reads"]))

    term_rows = list(read_table(args.v4_term_evidence)) if args.v4_term_evidence and Path(args.v4_term_evidence).is_file() else []
    left_chains, right_chains, claimed_unplaced = (
        select_terminal_chains(original, term_rows, 3) if term_rows else ({}, {}, set())
    )
    claimed_unplaced = set(claimed_unplaced)
    embedded_unplaced_audit = []

    with TemporaryDirectory(dir=out_dir) as folder:
        # Load extracted v5 reads for Tier 5c & Tier 5d-1
        twohop_path = out_dir / "tier5c_unplaced_2hop.tsv"
        twohop_rows = list(read_table(twohop_path)) if twohop_path.is_file() else []
        chim_path = out_dir / "tier5d_chimeric_tip.tsv"
        chim_rows = list(read_table(chim_path)) if chim_path.is_file() else []

        by_twohop = defaultdict(list)
        by_chim = defaultdict(list)
        for tech, fq in (("HiFi", args.hifi_fq), ("ONT", args.ont_fq)):
            if not Path(fq).is_file() or Path(fq).stat().st_size == 0:
                continue
            th_sub = [r for r in twohop_rows if r["tech"] == tech]
            ch_sub = [r for r in chim_rows if r["tech"] == tech]
            if th_sub:
                for k, ev in selected_segments(
                    fq, th_sub,
                    lambda r: (r["seq"], int(r["gap_start"]), int(r["gap_end"]), r["unplaced"], r["u_strand"], r["side"]),
                ).items():
                    by_twohop[k].extend(ev)
            if ch_sub:
                for k, ev in selected_segments(
                    fq, ch_sub,
                    lambda r: (r["seq"], int(r["gap_start"]), int(r["gap_end"])),
                ).items():
                    by_chim[k].extend(ev)

        # --- Tier 5c: 2-Hop Unplaced Contig Internal Gap Embedding ---
        th_grouped = defaultdict(lambda: {"L": [], "R": []})
        u_rival = defaultdict(Counter)
        for r in twohop_rows:
            gkey = (r["seq"], int(r["gap_start"]), int(r["gap_end"]))
            u, ust, side = r["unplaced"], r["u_strand"], r["side"]
            th_grouped[gkey, u, ust][side].append(r)
            u_rival[u][gkey, ust] += 1

        closed_5c = 0
        for (gkey, u, ust), sides in sorted(
            th_grouped.items(), key=lambda kv: -(len(kv[1]["L"]) + len(kv[1]["R"]))
        ):
            if closures[gkey][0] is not None or u in claimed_unplaced:
                continue
            if len(sides["L"]) < 2 or len(sides["R"]) < 2:
                continue
            top2 = u_rival[u].most_common(2)
            if len(top2) > 1 and top2[0][1] < 2.5 * top2[1][1]:
                continue
            chrom, a, b = gkey
            ulen = original.records[u][0]
            flank_L_tip = original.fetch(chrom, max(0, a - 60_000), a)
            flank_R_tip = original.fetch(chrom, b, min(original.records[chrom][0], b + 60_000))
            u_full = original.fetch(u) if ust == "+" else reverse_complement(original.fetch(u))
            u_prefix = u_full[:min(60_000, ulen)]
            u_suffix = u_full[max(0, ulen - 60_000):]

            res_L = resolve_twohop_junction(
                flank_L_tip, u_prefix, sides["L"], by_twohop[chrom, a, b, u, ust, "L"], args, folder
            )
            if res_L is None:
                continue
            sep_L, lt_flank, trim_u_pre, st_L = res_L

            res_R = resolve_twohop_junction(
                u_suffix, flank_R_tip, sides["R"], by_twohop[chrom, a, b, u, ust, "R"], args, folder
            )
            if res_R is None:
                continue
            sep_R, trim_u_suf, rt_flank, st_R = res_R
            if trim_u_pre + trim_u_suf >= ulen:
                continue
            full_patch = sep_L + u_full[trim_u_pre:ulen - trim_u_suf] + sep_R
            if not re.fullmatch(r"[ACGT]+", full_patch):
                continue
            if not trim_preserves_sunk(sunk, original, chrom, a, b, lt_flank, rt_flank, full_patch):
                continue
            sup_5c = min(len(sides["L"]), len(sides["R"]))
            closures[gkey] = (full_patch, lt_flank, rt_flank, f"tier5c_unplaced_2hop_{u}", sup_5c)
            claimed_unplaced.add(u)
            embedded_unplaced_audit.append((chrom, a, b, u, ulen, ust, st_L, st_R, len(sides["L"]), len(sides["R"]), len(full_patch), lt_flank, rt_flank))
            closed_5c += 1
        print(f"[Tier 5c 2-Hop Unplaced] Embedded {closed_5c} unplaced contigs gaplessly into internal gaps.", flush=True)

        # --- Tier 5d-1: Genome-Wide MAPQ>=30 Chimeric-Tip Trimming + Anchored POA ---
        chim_by_gap = defaultdict(list)
        for r in chim_rows:
            chim_by_gap[r["seq"], int(r["gap_start"]), int(r["gap_end"])].append(r)

        closed_5d1 = 0
        for gkey, rlist in sorted(chim_by_gap.items()):
            if closures[gkey][0] is not None:
                continue
            chrom, a, b = gkey
            by_id = {(r["tech"], r["read"]): r for r in rlist}
            group = [(t, nm, s, int(by_id[t, nm]["q_delta"])) for t, nm, s in by_chim[gkey] if (t, nm) in by_id and s]
            if len(group) < 3:
                continue
            wL = min(145_000, a)
            wR = min(145_000, original.records[chrom][0] - b)
            left_wide = original.fetch(chrom, a - wL, a)
            right_wide = original.fetch(chrom, b, b + wR)
            proj = project_anchored_slices(left_wide, right_wide, group, args, folder)
            if proj is not None:
                LT, RT, sliced = proj
                if len(sliced) >= 3:
                    med_l = median(len(p) for _, _, p in sliced)
                    coh = [x for x in sliced if abs(len(x[2]) - med_l) <= max(1000, 0.20 * med_l)]
                    if len(coh) >= 3:
                        cons, _, cnt = consensus(coh, args.abpoa, folder, min_reads=3, force_poa=True, len_tol=0.20)
                        if cons is not None and len(cons) <= 160_000 and not is_low_complexity(cons):
                            closures[gkey] = (cons, LT, RT, "tier5d_chimeric_tip_poa", cnt)
                            closed_5d1 += 1
        print(f"[Tier 5d-1 Chimeric-Tip POA] Rescued {closed_5d1} gaps with unsupported chimeric contig tips.", flush=True)

        # --- Tier 5d-2: Per-Gap Local Flye Mini-Assembly Bridges (from Server 51) ---
        closed_5d2 = 0
        if args.flye_tsv and Path(args.flye_tsv).is_file() and args.flye_fa and Path(args.flye_fa).is_file() and Path(args.flye_fa).stat().st_size > 0:
            org_bad_flye = screen_organelle_ids(args.flye_fa, args.organelle_ref, args.minimap2, threads=args.threads)
            flye_seqs = read_simple_fasta(args.flye_fa)
            for r in read_table(args.flye_tsv):
                gid = r["gid"]
                if gid in org_bad_flye or gid not in flye_seqs:
                    continue
                chrom, a_s, b_s = gid.split("__")
                gkey = (chrom, int(a_s), int(b_s))
                if gkey not in closures or closures[gkey][0] is not None:
                    continue
                x, y = int(r["x"]), int(r["y"])
                lt, rt = int(r["lt"]), int(r["rt"])
                sub = flye_seqs[gid]
                if y >= x:
                    patch, lt_eff, rt_eff = sub, lt, rt
                else:
                    ov = x - y
                    b_pos = gkey[2] + rt
                    if b_pos + ov > original.records[chrom][0]:
                        continue
                    ref_right = original.fetch(chrom, b_pos, b_pos + ov)
                    if len(sub) != ov or sum(c1 == c2 for c1, c2 in zip(ref_right, sub)) < 0.975 * ov:
                        continue
                    patch, lt_eff, rt_eff = "", lt, rt + ov
                if not re.fullmatch(r"[ACGT]*", patch):
                    continue
                if not trim_preserves_sunk(sunk, original, chrom, gkey[1], gkey[2], lt_eff, rt_eff, patch):
                    continue
                closures[gkey] = (patch, lt_eff, rt_eff, "tier5d_local_ul_miniasm_racon", 3)
                closed_5d2 += 1
        print(f"[Tier 5d-2 Local Flye] Rescued {closed_5d2} multi-read overhanging gaps via Flye mini-assembly.", flush=True)

        # --- Emit Final primary.gapfilled.fa + Audits (inheriting exact terminal bridges from v4) ---
        usable_term_rows = [r for r in term_rows if -60_000 <= int(r["q_delta"]) <= 150_000]
        by_term = defaultdict(list)
        for tech, fq in (("HiFi", args.v4_hifi_fq), ("ONT", args.v4_ont_fq), ("ONT_ALL", args.v4_ont_all_fq)):
            if not fq or not Path(fq).is_file() or Path(fq).stat().st_size == 0:
                continue
            t_sub = [r for r in usable_term_rows if r["tech"] == tech]
            if t_sub:
                for k, ev in selected_segments(
                    fq, t_sub, lambda r: (r["left_seq"], r["left_strand"], r["right_seq"], r["right_strand"])
                ).items():
                    by_term[k].extend(ev)

        gaps = gap_intervals(original)
        results = []
        term_audit = []

        def resolve_term_junction(l_seq, l_st, r_seq, r_st, bridge_rows):
            l_tip = oriented_tip(original, l_seq, l_st, "suffix", 60_000)
            r_tip = oriented_tip(original, r_seq, r_st, "prefix", 60_000)
            med_delta = median(int(r["q_delta"]) for r in bridge_rows)
            if med_delta < 500:
                ov = exact_suffix_prefix_overlap(l_tip, r_tip, min_ov=100)
                if ov > 0:
                    return "", 0, ov, f"exact_overlap_{ov}bp", len(bridge_rows)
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

        def filled_chunks(seq_name, trim_left=0, trim_right=0):
            previous = trim_left
            end_limit = original.records[seq_name][0] - trim_right
            ranges = gaps.get(seq_name, [])
            for i, (a, b) in enumerate(ranges):
                key = (seq_name, a, b)
                patch, lt, rt, status, count = closures[key]
                limit = ranges[i + 1][0] if i + 1 < len(ranges) else end_limit
                if a - lt < previous or b + rt > limit:
                    patch, lt, rt, status, count = None, 0, 0, "overlapping_edit", 0
                yield from original.chunks(seq_name, previous, a - lt)
                yield original.fetch(seq_name, a, b) if patch is None else patch
                previous = b + rt
                ont_n, hifi_n = meta_counts.get(key, (0, 0))
                results.append((seq_name, a, b, status, count, ont_n, hifi_n,
                                "" if patch is None else len(patch), lt, rt))
            yield from original.chunks(seq_name, previous, end_limit)

        out_fa_tmp = str(args.out_fasta) + ".tmp"
        with open(out_fa_tmp, "w") as handle:
            for name in original.records:
                if name in claimed_unplaced:
                    continue

                def full_pieces():
                    l_chain = left_chains.get(name, [])
                    r_chain = right_chains.get(name, [])
                    l_resolved = []
                    for idx, (u, su, b_rows) in enumerate(l_chain):
                        nxt_seq, nxt_st = (l_chain[idx + 1][0], l_chain[idx + 1][1]) if idx + 1 < len(l_chain) else (name, "+")
                        sep, lt_trim, ov_trim, j_status, sup = resolve_term_junction(u, su, nxt_seq, nxt_st, b_rows)
                        ont_n = sum(r["tech"].startswith("ONT") for r in b_rows)
                        hifi_n = sum(r["tech"] == "HiFi" for r in b_rows)
                        term_audit.append((name, "left", u, original.records[u][0], su, j_status, sup, ont_n, hifi_n, len(sep), ov_trim, lt_trim))
                        l_resolved.append((u, su, sep, lt_trim, ov_trim))

                    r_resolved = []
                    prev_seq, prev_st = name, "+"
                    for u, su, b_rows in r_chain:
                        sep, lt_trim, ov_trim, j_status, sup = resolve_term_junction(prev_seq, prev_st, u, su, b_rows)
                        ont_n = sum(r["tech"].startswith("ONT") for r in b_rows)
                        hifi_n = sum(r["tech"] == "HiFi" for r in b_rows)
                        term_audit.append((name, "right", u, original.records[u][0], su, j_status, sup, ont_n, hifi_n, len(sep), ov_trim, lt_trim))
                        r_resolved.append((u, su, sep, lt_trim, ov_trim))
                        prev_seq, prev_st = u, su

                    trim_prefix = 0
                    for u, su, sep, lt_trim, ov_trim in l_resolved:
                        ulen = original.records[u][0]
                        if su == "+":
                            yield from original.chunks(u, trim_prefix, ulen - lt_trim, "+")
                        else:
                            yield from original.chunks(u, lt_trim, ulen - trim_prefix, "-")
                        if sep:
                            yield sep
                        trim_prefix = ov_trim

                    chr_right_trim = r_resolved[0][3] if r_resolved else 0
                    yield from filled_chunks(name, trim_left=trim_prefix, trim_right=chr_right_trim)

                    for idx, (u, su, sep, lt_trim, ov_trim) in enumerate(r_resolved):
                        nxt_lt = r_resolved[idx + 1][3] if idx + 1 < len(r_resolved) else 0
                        ulen = original.records[u][0]
                        if sep:
                            yield sep
                        if su == "+":
                            yield from original.chunks(u, ov_trim, ulen - nxt_lt, "+")
                        else:
                            yield from original.chunks(u, nxt_lt, ulen - ov_trim, "-")

                write_fasta(handle, name, full_pieces())
        os.replace(out_fa_tmp, args.out_fasta)

    write_table(args.out_audit, ("seq", "start", "end", "status", "support", "ont_reads",
                                 "hifi_reads", "patch_bp", "left_trimmed_bp", "trimmed_bp"), results)
    write_table(args.out_term_audit,
                ("chromosome", "side", "bridged_scaffold", "scaffold_bp", "strand",
                 "junction_status", "supporting_reads", "ont_reads", "hifi_reads",
                 "inserted_bp", "trimmed_overlap_bp", "left_trimmed_bp"),
                term_audit)
    write_table(out_dir / "embedded_unplaced_audit.tsv",
                ("seq", "gap_start", "gap_end", "unplaced", "unplaced_bp", "u_strand",
                 "left_junction", "right_junction", "left_reads", "right_reads",
                 "full_patch_bp", "left_trimmed_bp", "right_trimmed_bp"),
                embedded_unplaced_audit)

    total_closed = sum(1 for r in results if r[7] != "")
    print(f"[v5-finalize] SUCCESS! Total closed internal gaps = {total_closed} / {len(results)} (remaining = {len(results) - total_closed})", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(required=True)

    s = sub.add_parser("tier5ab")
    s.add_argument("--original", required=True)
    s.add_argument("--v4-filled", required=True)
    s.add_argument("--v4-audit", required=True)
    s.add_argument("--v4-term-audit", default="")
    s.add_argument("--sunk", required=True)
    s.add_argument("--probe-tsv", required=True)
    s.add_argument("--option-a-fa", required=True)
    s.add_argument("--rutg-gfa", required=True)
    s.add_argument("--organelle-ref", required=True)
    s.add_argument("--minimap2", default="minimap2")
    s.add_argument("--threads", type=int, default=32)
    s.add_argument("--out-dir", required=True)
    s.set_defaults(run=cmd_tier5ab)

    s = sub.add_parser("scan-paf")
    s.add_argument("--original", required=True)
    s.add_argument("--sunk", required=True)
    s.add_argument("--v4-term-evidence", default="")
    s.add_argument("--paf", action="append", nargs=2, required=True, metavar=("TECH", "PAF"))
    s.add_argument("--out-dir", required=True)
    s.set_defaults(run=cmd_scan_paf)

    s = sub.add_parser("stage-flye-bundle")
    s.add_argument("--original", required=True)
    s.add_argument("--hifi-fq", required=True)
    s.add_argument("--ont-fq", required=True)
    s.add_argument("--out-dir", required=True)
    s.set_defaults(run=cmd_stage_flye_bundle)

    s = sub.add_parser("run-flye-batch")
    s.add_argument("--bundle-dir", required=True)
    s.add_argument("--flye", default="flye")
    s.add_argument("--minimap2", default="minimap2")
    s.add_argument("--total-threads", type=int, default=128)
    s.add_argument("--threads-per-job", type=int, default=8)
    s.set_defaults(run=cmd_run_flye_batch)

    s = sub.add_parser("finalize")
    s.add_argument("--original", required=True)
    s.add_argument("--sunk", required=True)
    s.add_argument("--v4-term-evidence", default="")
    s.add_argument("--v4-hifi-fq", default="")
    s.add_argument("--v4-ont-fq", default="")
    s.add_argument("--v4-ont-all-fq", default="")
    s.add_argument("--hifi-fq", required=True)
    s.add_argument("--ont-fq", required=True)
    s.add_argument("--flye-tsv", default="")
    s.add_argument("--flye-fa", default="")
    s.add_argument("--organelle-ref", required=True)
    s.add_argument("--minimap2", default="minimap2")
    s.add_argument("--abpoa", required=True)
    s.add_argument("--threads", type=int, default=32)
    s.add_argument("--out-dir", required=True)
    s.add_argument("--out-fasta", required=True)
    s.add_argument("--out-audit", required=True)
    s.add_argument("--out-term-audit", required=True)
    s.set_defaults(run=cmd_finalize)

    args = p.parse_args()
    args.run(args)


if __name__ == "__main__":
    main()
