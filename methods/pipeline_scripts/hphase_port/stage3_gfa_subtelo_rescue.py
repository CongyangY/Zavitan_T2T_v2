#!/usr/bin/env python3
"""Extend chromosome termini only along uniquely anchored, ONT-supported GFA paths."""
import argparse
import re
from collections import defaultdict

from rye_stage_io import Bed, CHROMS, Fasta, read_paf, reverse_complement, write_fasta, write_table
from stage3_sunk_graph_scaffold import agp_rows

FAMILIES = {"pSc119.2", "pSc200", "pSc250", "TaiI", "45S_rDNA", "5S_rDNA", "CentT566", "GAA_sat", "pAs1"}


def flip(strand):
    return {"+": "-", "-": "+"}[strand]


def graph_edges(path, contigs):
    outgoing = defaultdict(set)
    with open(path) as handle:
        for line in handle:
            if not line.startswith("L\t"):
                continue
            _, a, sa, b, sb, overlap, *_ = line.rstrip().split("\t")
            match = re.fullmatch(r"(\d+)M", overlap)
            if a in contigs.records and b in contigs.records and a != b and match:
                length = int(match[1])
                outgoing[a, sa].add(((b, sb), length))
                outgoing[b, flip(sb)].add(((a, flip(sa)), length))
    return outgoing


def anchored_ends(args, contigs, edges):
    needed = {node[0] for node in edges}
    needed.update(b for neighbors in edges.values() for (b, _), _ in neighbors)
    sunk = Bed(args.sunk)
    alignments = defaultdict(dict)
    for p in read_paf(args.ont_paf):
        if (p.target not in needed or p.mapq < args.mapq or p.identity < args.identity
                or p.end - p.start < args.anchor_length):
            continue
        size = contigs.records[p.target][0]
        if size != p.tlen:
            raise ValueError(f"PAF and FASTA disagree for {p.target}")
        limits = (("left", 0, min(size, args.end_window)),
                  ("right", max(0, size - args.end_window), size))
        for side, lo, hi in limits:
            if sunk.overlap(p.target, max(lo, p.start), min(hi, p.end)) < args.anchor_bp:
                continue
            # Both the alignment and its independent SUNk support must reach the end window.
            if min(p.end, hi) - max(p.start, lo) < args.anchor_length:
                continue
            key = p.target, side, p.strand
            if p.query in alignments[key]:
                previous = alignments[key][p.query]
                if previous != p:
                    alignments[key][p.query] = None
                continue
            alignments[key][p.query] = p
    return alignments


def junction_reads(a, b, overlap, alignments, max_bridge):
    a_name, a_strand = a
    b_name, b_strand = b
    a_end = "right" if a_strand == "+" else "left"
    b_end = "left" if b_strand == "+" else "right"
    result = set()
    # A read can traverse the path in either direction.
    for sign in "+-":
        aa = alignments[a_name, a_end, a_strand if sign == "+" else flip(a_strand)]
        bb = alignments[b_name, b_end, b_strand if sign == "+" else flip(b_strand)]
        for name in aa.keys() & bb.keys():
            left, right = aa[name], bb[name]
            if left is None or right is None or left.qlen != right.qlen:
                continue
            lo, hi = left.oriented_query(a_strand)
            start, end = right.oriented_query(b_strand)
            reference_tails = (left.tlen - left.end if a_strand == "+" else left.start)
            reference_tails += (right.start if b_strand == "+" else right.tlen - right.end)
            if lo < start and hi < end and abs(start - hi - reference_tails + overlap) <= max_bridge:
                result.add(name)
    return result


def oriented_piece(fasta, name, strand, start, end):
    if strand == "+":
        return fasta.fetch(name, start, end)
    size = fasta.records[name][0]
    return reverse_complement(fasta.fetch(name, size-end, size-start))


def proposals(args, chrom, end, seq, contigs, unplaced, markers, edges, alignments, audit):
    terminal = seq[0] if end == "left" else seq[-1]
    reason = "terminal_component_unresolved"
    if terminal[4] in {"N", "U"} or terminal[-1] not in {"+", "-"}:
        audit.append((chrom, end, reason, "", "", "", "", 0, ""))
        return []
    name, start, stop, strand = terminal[5:]
    outward_high = (strand == "+") == (end == "right")
    outward_untrimmed = (int(stop) == contigs.records[name][0]) if outward_high else (int(start) == 1)
    if name not in contigs.records or not outward_untrimmed:
        audit.append((chrom, end, reason, name, "", "", "", 0, ""))
        return []
    strand = flip(strand) if end == "left" else strand
    def visit(current, path, inherited):
        if len(path) >= args.max_nodes:
            return []
        matches = []
        for next_node, overlap in sorted(edges[current]):
            name, strand = next_node
            if name not in unplaced or any(item[0][0] == name for item in path):
                continue
            size = contigs.records[name][0]
            previous_size = contigs.records[current[0]][0]
            reads = junction_reads(current, next_node, overlap, alignments, args.max_bridge)
            if inherited is not None:
                reads &= inherited
            status = "eligible"
            if len(reads) < args.min_reads:
                status = "insufficient_unique_UL"
            elif overlap >= min(size, previous_size) or (
                overlap and oriented_piece(contigs, *current, previous_size-overlap, previous_size) !=
                oriented_piece(contigs, *next_node, 0, overlap)
            ):
                status = "overlap_conflict"
            audit.append((chrom, end, status, "".join(current), name, strand, overlap,
                          len(reads), ",".join(sorted(reads))))
            if status == "eligible":
                step = path + [(next_node, overlap)]
                onward = visit(next_node, step, reads)
                matches.extend(onward or [step])
        return matches
    paths = visit((name, strand), [], None)
    if len(paths) == 1 and not any(node[0] in markers for node, _ in paths[0]):
        audit.append((chrom, end, "no_repeat_candidate", name, "", "", "", 0, ""))
        return []
    return paths


def add_components(rows, additions, contigs, chrom, side):
    if side == "left":
        additions = list(reversed(additions))
    for (name, strand), overlap in additions:
        length = contigs.records[name][0]
        if side == "left":
            strand = flip(strand)
        # Canonical contig coordinates after trimming the overlapped outward prefix.
        start, stop = (overlap + 1, length) if (strand == "+") == (side == "right") else (1, length-overlap)
        rows.append([chrom, "0", "0", "0", "W", name, str(start), str(stop), strand])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("fasta", "agp", "contigs", "gfa", "sunk", "ont_paf", "repeats",
                 "out", "out_agp", "audit"):
        parser.add_argument(name)
    parser.add_argument("--mapq", type=int, default=30)
    parser.add_argument("--identity", type=float, default=0.9)
    parser.add_argument("--min-reads", type=int, default=2)
    parser.add_argument("--end-window", type=int, default=100_000)
    parser.add_argument("--anchor-length", type=int, default=5_000)
    parser.add_argument("--anchor-bp", type=int, default=500)
    parser.add_argument("--max-bridge", type=int, default=5_000)
    parser.add_argument("--max-nodes", type=int, default=4)
    args = parser.parse_args()
    contigs, scaffolds = Fasta(args.contigs), Fasta(args.fasta)
    agps = {chrom: rows for chrom, rows in agp_rows(args.agp).items() if chrom in CHROMS}
    placed = [row[5] for rows in agps.values() for row in rows if row[4] not in {"N", "U"}]
    if len(placed) != len(set(placed)) or set(placed) - contigs.records.keys():
        raise ValueError("A chromosome component is reused or missing from its input lineage")
    unplaced = contigs.records.keys() - set(placed)
    markers = set()
    with open(args.repeats) as handle:
        for name, start, stop, family in map(str.split, handle):
            if family in FAMILIES and int(stop) - int(start) >= 60:
                markers.add(name)
    edges = graph_edges(args.gfa, contigs)
    alignments = anchored_ends(args, contigs, edges)
    audit, options = [], {}
    for chrom, rows in agps.items():
        size = scaffolds.records[chrom][0]
        for side in ("left", "right"):
            if side == "left":
                distal = scaffolds.fetch(chrom, 0, min(1_000, size))
            else:
                distal = reverse_complement(scaffolds.fetch(chrom, max(0, size-1_000), size))
            if "CCCTAAA" * 10 in distal:
                audit.append((chrom, side, "terminal_telomere_present", "", "", "", "", 0, ""))
                continue
            paths = proposals(args, chrom, side, rows, contigs, unplaced, markers, edges, alignments, audit)
            if len(paths) == 1:
                options[chrom, side] = paths[0]
            if len(paths) != 1:
                audit.append((chrom, side, "ambiguous_paths" if paths else "no_supported_path",
                              "", "", "", "", 0, ""))
    claims = defaultdict(set)
    for origin, path in options.items():
        for (name, _), _ in path:
            claims[name].add(origin)
    rescued = set()
    with open(args.out, "w") as out, open(args.out_agp, "w") as agp:
        for chrom in agps:
            rows = []
            for side in ("left", "right"):
                path = options.get((chrom, side), [])
                if any(len(claims[name]) > 1 for (name, _), _ in path):
                    audit.append((chrom, side, "competing_chromosome_ends", "", "", "", "", 0, ""))
                    path = []
                add_components(rows, path, contigs, chrom, side)
                for (name, strand), overlap in path:
                    rescued.add(name)
                    audit.append((chrom, side, "rescued", "", name, strand, overlap, "", ""))
                if side == "left":
                    rows.extend(agps[chrom])
            pos = 0
            def sequence():
                nonlocal pos
                for part, row in enumerate(rows, 1):
                    is_gap = row[4] in {"N", "U"}
                    length = int(row[5]) if is_gap else int(row[7]) - int(row[6]) + 1
                    print(chrom, pos + 1, pos + length, part, *row[4:], sep="\t", file=agp)
                    pos += length
                    if is_gap:
                        yield "N" * length
                    else:
                        yield from contigs.chunks(row[5], int(row[6])-1, int(row[7]), row[8])
            write_fasta(out, chrom, sequence())
        for name in contigs.records:
            if name not in unplaced or name in rescued:
                continue
            size = contigs.records[name][0]
            write_fasta(out, name, contigs.chunks(name))
            print(name, 1, size, 1, "W", name, 1, size, "+", sep="\t", file=agp)
    write_table(args.audit, ("chromosome", "end", "status", "from_oriented", "component",
                             "outward_strand", "overlap_bp", "supporting_ul", "read_ids"), audit)


if __name__ == "__main__":
    main()
