#!/usr/bin/env python3
"""Filter independent hifiasm graphs using per-organelle query coverage."""
import argparse
import hashlib
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

from rye_stage_io import LINEAGES, merge_intervals, read_paf, reverse_complement, write_fasta, write_table


def segments(path):
    with open(path) as graph:
        for line in graph:
            if line.startswith("S\t"):
                _, name, seq, *_ = line.rstrip("\r\n").split("\t", 3)
                if not seq or seq == "*":
                    raise ValueError(f"{path}: segment {name} lacks bases")
                yield name, seq.upper(), line


def align(graph, reference, minimap2, threads, paf):
    with paf.open("w") as out, subprocess.Popen(
        [str(minimap2), "-x", "asm5", "-c", "-t", str(threads), "-N", "20", str(reference), "-"],
        stdin=subprocess.PIPE, stdout=out, text=True,
    ) as mm:
        for name, seq, _ in segments(graph):
            write_fasta(mm.stdin, name, (seq,))
        mm.stdin.close()
        if mm.wait():
            raise RuntimeError(f"minimap2 failed for {graph}")


def organelle_hits(path):
    groups = defaultdict(list)
    for hit in read_paf(path):
        if hit.matches * 100 >= 98 * hit.block:
            groups[hit.query, hit.target, hit.strand].append(hit)
    best = {}
    for (name, target, strand), hits in groups.items():
        covered = sum(end - start for start, end in merge_intervals((h.qstart, h.qend) for h in hits))
        total = sum(h.block for h in hits)
        record = (covered, sum(h.matches for h in hits) / total, target, strand, hits[0].qlen)
        if name not in best or record > best[name]:
            best[name] = record
    return best


def fingerprint(sequence):
    digest = hashlib.sha256(sequence.encode("ascii")).hexdigest()
    reverse = hashlib.sha256(reverse_complement(sequence).encode("ascii")).hexdigest()
    return min(digest, reverse)


def lineage_check(data, path, main_bp=1_000_000, inbred=False):
    failed = False
    active_lineages = [l for l in LINEAGES if l in data]
    fingerprint_sets = {
        name: hashlib.sha256("".join(sorted(digest for digest, _ in records.values())).encode("ascii")).hexdigest()
        for name, records in data.items()
    }
    rows = []
    for i, one in enumerate(active_lineages):
        for two in active_lineages[i+1:]:
            a = Counter(data[one].values())
            b = Counter(data[two].values())
            shared = a & b
            main_count = sum(count for (_, size), count in shared.items() if size >= main_bp)
            exact_set = a == b
            reject = (not inbred) and (exact_set or (one == "hap1" and two == "hap2" and main_count > 0))
            failed |= reject
            rows.append((one, two, len(data[one]), len(data[two]), sum(shared.values()), main_count,
                         sum(size * count for (_, size), count in shared.items()),
                         str(exact_set).lower(), fingerprint_sets[one], fingerprint_sets[two], "FAIL" if reject else "PASS"))
    write_table(path, ("lineage_1", "lineage_2", "sequences_1", "sequences_2", "shared_exact_sequences",
                       "shared_at_least_1Mb", "shared_bp", "identical_sequence_multisets", "set_sha256_1", "set_sha256_2", "status"), rows)
    if failed:
        raise RuntimeError(f"Lineage duplication detected. See {path}")


def run(graphs, pafs, output, inbred=False):
    output.mkdir(parents=True, exist_ok=True)
    retained_by_lineage = {}
    audit_rows = []
    active_lineages = list(graphs.keys())
    for lineage in active_lineages:
        graph, paf = graphs[lineage], pafs[lineage]
        matches = organelle_hits(paf)
        all_seen, retained = set(), {}
        with (output / f"{lineage}.filtered.fa.partial").open("w") as fa, (
            output / f"{lineage}.filtered.gfa.partial"
        ).open("w") as gfa:
            print("H\tVN:Z:1.0", file=gfa)
            for name, seq, source_record in segments(graph):
                if name in all_seen:
                    raise ValueError(f"{graph}: repeated S record {name}")
                all_seen.add(name)
                covered, identity, organelle, strand, qlen = matches.get(name, (0, 0., ".", ".", len(seq)))
                if qlen != len(seq):
                    raise ValueError(f"{graph}: PAF query length mismatch for {name}")
                has_telo = bool(re.search(r"(?:CCCTAAA){10}|(?:TTTAGGG){10}", seq))
                remove = len(seq) < 500_000 and not has_telo and covered * 100 >= 95 * len(seq)
                if not remove:
                    retained[name] = fingerprint(seq), len(seq)
                    write_fasta(fa, name, (seq,))
                    gfa.write(source_record)
                audit_rows.append((lineage, name, len(seq), organelle, strand, covered, f"{covered/len(seq):.8f}",
                                   f"{identity:.8f}", "removed" if remove else "retained"))
            if not retained or not matches.keys() <= all_seen:
                raise ValueError(f"{graph}: missing retained segments or PAF query IDs absent from graph")
            with graph.open() as source:
                for line in source:
                    if line.startswith("L\t"):
                        f = line.split("\t")
                        if f[1] not in all_seen or f[3] not in all_seen:
                            raise ValueError(f"{graph}: edge references an unknown segment")
                        if f[1] in retained and f[3] in retained:
                            gfa.write(line)
        retained_by_lineage[lineage] = retained
    write_table(output / "organelle_filter_audit.tsv",
                ("lineage", "segment", "contig_bp", "best_organelle", "strand", "high_identity_aligned_bp",
                 "aligned_query_frac", "weighted_identity", "decision"), audit_rows)
    lineage_check(retained_by_lineage, output / "lineage_sha256_check.tsv", inbred=inbred)
    for lineage in active_lineages:
        for ext in ("fa", "gfa"):
            path = output / f"{lineage}.filtered.{ext}"
            Path(f"{path}.partial").rename(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lineages", nargs="+", default=list(LINEAGES))
    parser.add_argument("--gfa", required=True, nargs="+", type=Path)
    parser.add_argument("--paf", nargs="+", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--minimap2", type=Path)
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--inbred", action="store_true", help="Allow homozygous contig sharing across hap1/hap2")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if len(args.gfa) != len(args.lineages):
        parser.error("--gfa count must match --lineages")
    args.out.mkdir(parents=True, exist_ok=True)
    graphs = dict(zip(args.lineages, args.gfa))
    if args.paf:
        if len(args.paf) != len(args.lineages):
            parser.error("--paf count must match --lineages")
        pafs = dict(zip(args.lineages, args.paf))
    else:
        if not args.reference or not args.minimap2:
            parser.error("--reference and --minimap2 are required when generating PAF")
        pafs = {branch: args.out / f"{branch}.organelle.paf" for branch in args.lineages}
        for branch in args.lineages:
            align(graphs[branch], args.reference, args.minimap2, args.threads, pafs[branch])
    run(graphs, pafs, args.out, inbred=args.inbred)


if __name__ == "__main__":
    try:
        main()
    except (RuntimeError, ValueError) as error:
        sys.exit(str(error))
