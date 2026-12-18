#!/usr/bin/env python3
"""Apply the Stage 2 organelle rule to p_utg and emit removal candidates for probe screening."""
import argparse
import re
from pathlib import Path

from rye_stage_io import write_fasta, write_table
from stage2_organelle_filter import align, organelle_hits, segments


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("gfa", "refs", "minimap2", "work"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--threads", type=int, required=True)
    args = parser.parse_args()
    paf = args.work / "organelle.paf"
    align(args.gfa, args.refs, args.minimap2, args.threads, paf)
    hits = organelle_hits(paf)
    retained, seen, audit = set(), set(), []
    with (args.work / "p_utg.filtered.fa").open("w") as fa, (args.work / "removed.fa").open("w") as removed:
        for node, seq, _ in segments(args.gfa):
            if node in seen:
                raise ValueError(f"duplicate segment {node}")
            seen.add(node)
            size = len(seq)
            covered, identity, target, strand, qlen = hits.get(node, (0, 0, ".", ".", size))
            if qlen != size:
                raise ValueError(f"PAF query length mismatch at {node}")
            has_telo = bool(re.search(r"(?:CCCTAAA){10}|(?:TTTAGGG){10}", seq))
            drop = size < 500_000 and not has_telo and 100 * covered >= 95 * size
            if not drop:
                retained.add(node)
            write_fasta(removed if drop else fa, node, (seq,))
            audit.append((node, size, target, strand, covered, identity, "removed" if drop else "retained"))
    if not retained or hits.keys() - seen:
        raise ValueError("no retained p_utg segments or unexpected PAF names")
    # Preserve original S tags (including depth), GFA links and their overlaps.
    with args.gfa.open() as source, (args.work / "p_utg.filtered.gfa").open("w") as graph:
        for line in source:
            kind = line[:2]
            if kind == "L\t":
                fields = line.split("\t", 5)
                if fields[1] not in seen or fields[3] not in seen:
                    raise ValueError(f"unknown GFA link endpoint: {line}")
                if fields[1] in retained and fields[3] in retained:
                    graph.write(line)
            elif kind == "H\t" or (kind == "S\t" and line.split("\t", 2)[1] in retained):
                graph.write(line)
    write_table(args.work / "p_utg.organelle_audit.tsv",
                ("unitig", "bp", "organelle", "strand", "high_identity_bp", "identity", "decision"), audit)


if __name__ == "__main__":
    main()
