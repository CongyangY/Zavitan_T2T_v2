#!/usr/bin/env python3
"""Hi-C anchor filtering, scaffold orientation and CENH3 evidence."""
import argparse
import itertools
import math
import re
import sys
from collections import Counter, defaultdict
from statistics import median

from rye_stage_io import CHROMS, Bed, Fasta, merge_intervals, read_paf, write_fasta, write_table

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
MATE_SUFFIX = re.compile(r"/[12]$")
SATELLITE_FAMILIES = {"pSc119.2", "pSc200", "pSc250", "TaiI", "45S_rDNA", "5S_rDNA", "CentT566", "GAA_sat", "pAs1"}
RETROELEMENT_FAMILIES = {"Cereba", "Bilby", "Quinta"}


def rank(values):
    ranks = [0] * len(values)
    order = sorted(range(len(values)), key=values.__getitem__)
    first = 0
    for _, group in itertools.groupby(order, key=values.__getitem__):
        same = list(group)
        for index in same:
            ranks[index] = first + (len(same) - 1) / 2
        first += len(same)
    return ranks


def rho(x, y):
    if len(x) < 2:
        return None
    x, y = rank(x), rank(y)
    mean = (len(x) - 1) / 2
    a, b = [v - mean for v in x], [v - mean for v in y]
    denominator = math.sqrt(sum(v*v for v in a) * sum(v*v for v in b))
    return sum(i*j for i, j in zip(a, b)) / denominator if denominator else None


def merge_sunk(_):
    current = None
    for line in sys.stdin:
        name, start, end, *_ = line.split()
        start, end = int(start), int(end)
        if current and current[0] == name and start <= current[2]:
            current = (name, current[1], max(end, current[2]))
        else:
            if current:
                print(*current, sep="\t")
            current = (name, start, end)
    if current:
        print(*current, sep="\t")


def clean_sam_name(row):
    name, fields = row.split("\t", 1)
    return MATE_SUFFIX.sub("", name), fields


def normalize_hic_names(_):
    for row in sys.stdin:
        if row.startswith("@"):
            sys.stdout.write(row)
        else:
            name, fields = clean_sam_name(row)
            sys.stdout.write(f"{name}\t{fields}")


def filter_hic(args):
    anchors = Bed(args.bed)
    counts = Counter()
    for line in sys.stdin:
        if line.startswith("@"):
            sys.stdout.write(line)
        else:
            rows = itertools.chain((line,), sys.stdin)
            records = ((row.split("\t", 1)) for row in rows) if args.names_normalized else map(clean_sam_name, rows)
            for name, group in itertools.groupby(records, key=lambda record: record[0]):
                counts["input_qnames"] += 1
                pair = []
                for _, fields in group:
                    flag, seq, start, mapq, cigar, _ = fields.split("\t", 5)
                    flag = int(flag)
                    if not flag & 1 or flag & 3852 or int(mapq) < args.mapq:
                        continue
                    position = int(start) - 1
                    anchored = 0
                    for length, op in CIGAR.findall(cigar):
                        length = int(length)
                        if op in "M=X":
                            anchored += anchors.overlap(seq, position, position + length)
                        if op in "MDN=X":
                            position += length
                    if anchored >= args.anchor_bp:
                        pair.append((flag & 192, fields))
                if len(pair) == 2 and {p[0] for p in pair} == {64, 128}:
                    counts["retained_pairs"] += 1
                    for _, fields in pair:
                        sys.stdout.write(f"{name}\t{fields}")
            break
    write_table(args.audit, ("metric", "value"),
                [(key, counts[key]) for key in ("input_qnames", "retained_pairs")])
    if not counts["retained_pairs"]:
        raise SystemExit("No paired Hi-C alignments pass SUNk and MAPQ filters")


def repeat_bed(args):
    regions = defaultdict(lambda: defaultdict(list))
    for line in sys.stdin:
        query, seq, lo, hi, size, probe_size = line.split()
        lo, hi, size, probe_size = map(int, (lo, hi, size, probe_size))
        family = query.split("|", 1)[0]
        if family in SATELLITE_FAMILIES and size >= min(150, math.ceil(probe_size * 0.70)):
            regions[seq][family].append((min(lo, hi) - 1, max(lo, hi)))
    if args.retro_paf:
        for hit in read_paf(args.retro_paf):
            family = hit.query.split("|", 1)[0]
            if family in RETROELEMENT_FAMILIES and hit.block >= 1000 and 10 * hit.matches >= 9 * hit.block:
                regions[hit.target][family].append((hit.start, hit.end))
    for seq, families in sorted(regions.items()):
        intervals = ((start, end, family) for family, hits in families.items()
                     for start, end in merge_intervals(hits))
        for start, end, family in sorted(intervals):
            print(seq, start, end, family, sep="\t")


def reference_chromosome(seqid):
    match = re.fullmatch(r"(?:chr)?([1-7][AB])", seqid, re.I)
    return f"chr{match[1].upper()}" if match else None


def transcripts(path):
    origins = {}
    gene = {}
    with open(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            seqid, _, feature, start, end, _, _, _, attr = line.rstrip().split("\t")
            if feature not in {"mRNA", "transcript"}:
                continue
            chrom = reference_chromosome(seqid)
            if chrom is None:
                continue
            attrs = {}
            for pair in attr.split(";"):
                key, sep, value = pair.partition("=")
                if key and sep:
                    attrs[key] = value
            identifier = attrs["ID"]
            match = re.match(r"(?:TRIDC|TdZav(?:\.v\d+\.)?(?:chr)?)([1-7][AB])G", identifier, re.I)
            if match and chrom != f"chr{match[1].upper()}":
                raise ValueError(f"{path}:{line_number}: transcript {identifier} indicates chr{match[1].upper()} "
                                 f"but GFF sequence {seqid} maps to {chrom}")
            parent = attrs.get("Parent", identifier)
            origins[identifier] = (chrom, (int(start) + int(end)) // 2)
            gene[identifier] = parent
    return origins, gene


def agp_rows(path):
    groups = defaultdict(list)
    with open(path) as handle:
        for line in handle:
            if line.strip() and not line.startswith("#"):
                row = line.rstrip().split("\t")
                if len(row) != 9:
                    raise ValueError(f"AGP needs nine columns: {line.rstrip()}")
                groups[row[0]].append(row)
    return groups


def orient(args):
    fasta = Fasta(args.fasta)
    agp = agp_rows(args.agp)
    origins, gene = transcripts(args.gff)
    placements = defaultdict(list)
    for hit in read_paf(args.paf):
        if (hit.query in origins and hit.target in fasta.records and hit.mapq >= args.mapq
                and hit.qend - hit.qstart >= 0.8 * hit.qlen and hit.identity >= args.min_identity
                and hit.tags.get("tp", "P") == "P"):
            placements[hit.query].append(hit)
    votes = defaultdict(lambda: defaultdict(dict))
    for query, hits in placements.items():
        if len(hits) != 1:
            continue
        hit = hits[0]
        chromosome, reference = origins[query]
        item = (hit.matches, reference, (hit.start + hit.end) // 2)
        group = votes[hit.target][chromosome]
        if item > group.get(gene[query], (0, 0, 0)):
            group[gene[query]] = item
    audit, candidates = [], defaultdict(list)
    for seq, chromosomes in votes.items():
        chromosome, genes = max(chromosomes.items(), key=lambda item: len(item[1]))
        count = len(genes)
        fraction = count / sum(map(len, chromosomes.values()))
        _, reference, position = zip(*genes.values())
        correlation = rho(reference, position)
        span = max(position) - min(position)
        status = "insufficient_or_mixed"
        if (count >= args.min_genes and fraction >= args.dominance and correlation is not None
                and abs(correlation) >= args.min_rho and span >= args.min_span):
            candidates[chromosome].append((count, seq, "+" if correlation > 0 else "-"))
            status = "candidate"
        audit.append([seq, chromosome, count, fraction, span, correlation, status])
    assignments = {}
    for chromosome, matches in candidates.items():
        matches.sort(reverse=True)
        if len(matches) > 1 and matches[0][0] < args.winner_ratio * matches[1][0]:
            continue
        _, sequence, strand = matches[0]
        assignments[sequence] = (chromosome, strand)
    for row in audit:
        if row[0] in assignments:
            row[-1] = assignments[row[0]][1]
        elif row[-1] == "candidate":
            row[-1] = "competing_scaffold"
    write_table(args.audit, ("scaffold", "reference_chr", "genes", "dominant_fraction",
                            "span_bp", "spearman_rho", "orientation_or_status"), audit)
    if set(chrom for chrom, _ in assignments.values()) != set(args.chromosomes):
        missing = sorted(set(args.chromosomes) - {chrom for chrom, _ in assignments.values()})
        raise SystemExit(f"CDS evidence does not resolve all requested chromosomes: {missing}")
    with open(args.out, "w") as out, open(args.out_agp, "w") as out_agp:
        for seq in fasta.records:
            chrom, strand = assignments.get(seq, (seq, "+"))
            if seq not in assignments and chrom in args.chromosomes:
                raise ValueError(f"Unassigned scaffold name conflicts with chromosome {chrom}")
            write_fasta(out, chrom, fasta.chunks(seq, strand=strand))
            if seq not in agp:
                raise ValueError(f"No AGP rows for {seq}")
            rows = agp[seq] if strand == "+" else reversed(agp[seq])
            for part, row in enumerate(rows, 1):
                row = row.copy()
                row[0], row[3] = chrom, str(part)
                if strand == "-":
                    size = fasta.records[seq][0]
                    row[1], row[2] = str(size + 1 - int(row[2])), str(size + 1 - int(row[1]))
                    if row[4] not in {"N", "U"}:
                        row[8] = {"+": "-", "-": "+"}.get(row[8], row[8])
                print(*row, sep="\t", file=out_agp)


def fragments(args):
    bins = Counter()
    for line in sys.stdin:
        f = line.split("\t", 9)
        start, mate = int(f[3]), int(f[7])
        if f[6] not in {"=", f[2]} or min(start, mate) <= 0:
            continue
        midpoint = min(start, mate) - 1 + abs(int(f[8])) // 2
        bins[f[2], (midpoint // args.bin) * args.bin] += 1
    for (seq, start), count in sorted(bins.items()):
        print(seq, start, count, sep="\t")


def count_bins(path):
    with open(path) as handle:
        return {(chrom, int(start)): int(count) for chrom, start, count in map(str.split, handle)}


def cenh3(args):
    fasta = Fasta(args.fasta)
    from rye_stage_io import assembly_chromosomes
    chromosome_names = assembly_chromosomes(fasta)
    chip, control = count_bins(args.chip), count_bins(args.control)
    chip_total, control_total = sum(chip.values()), sum(control.values())
    if not min(chip_total, control_total):
        raise ValueError("CENH3 and input require nonzero uniquely mapped fragments")
    rows = []
    for chromosome in CHROMS:
        seq = chromosome_names.get(chromosome)
        if seq is None:
            rows.append((chromosome, "missing_chromosome", 0, "", "", "", "", "", ""))
            continue
        size = fasta.records[seq][0]
        peaks = []
        for start in range(0, size, args.bin):
            hits = chip.get((seq, start), 0)
            bg = control.get((seq, start), 0)
            ratio = (hits + 1) / (bg + 1) * control_total / chip_total
            if hits >= args.min_count and ratio >= args.fold:
                peaks.append((start, min(size, start + args.bin)))
        peaks = [(a, b) for a, b in merge_intervals(peaks) if b - a >= args.bin * args.min_bins]
        label = {0: "zero", 1: "single"}.get(len(peaks), "multiple")
        if peaks:
            for start, end in peaks:
                midpoint = (start + end) // 2
                arms = (start, size-end, "yes" if start < size-end else "no") if label == "single" else ("", "", "")
                rows.append((chromosome, label, len(peaks), start, end, midpoint, *arms))
        else:
            rows.append((chromosome, label, 0, "", "", "", "", "", ""))
    write_table(args.out, ("chromosome", "status", "n_peaks", "start", "end", "midpoint",
                           "left_arm_bp", "right_arm_bp", "left_arm_shorter"), rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(required=True)
    commands.add_parser("merge-sunk").set_defaults(run=merge_sunk)
    p = commands.add_parser("repeat-bed")
    p.add_argument("--retro-paf")
    p.set_defaults(run=repeat_bed)
    commands.add_parser("normalize-hi-c-names").set_defaults(run=normalize_hic_names)
    p = commands.add_parser("filter-hi-c")
    p.add_argument("bed")
    p.add_argument("audit")
    p.add_argument("--mapq", type=int, default=1)
    p.add_argument("--anchor-bp", type=int, default=31)
    p.add_argument("--names-normalized", action="store_true",
                   help="Input already passed through normalize-hi-c-names before name sorting")
    p.set_defaults(run=filter_hic)
    p = commands.add_parser("orient")
    for name in ("fasta", "agp", "gff", "paf", "out", "out_agp", "audit"):
        p.add_argument(name)
    p.add_argument("--chromosomes", nargs="+", default=CHROMS)
    p.add_argument("--mapq", type=int, default=30)
    p.add_argument("--min-identity", type=float, default=0.985)
    p.add_argument("--min-genes", type=int, default=30)
    p.add_argument("--min-span", type=int, default=10_000_000)
    p.add_argument("--dominance", type=float, default=0.8)
    p.add_argument("--min-rho", type=float, default=0.7)
    p.add_argument("--winner-ratio", type=float, default=2.0)
    p.set_defaults(run=orient)
    p = commands.add_parser("fragments")
    p.add_argument("--bin", type=int, default=100_000)
    p.set_defaults(run=fragments)
    p = commands.add_parser("cenh3")
    for name in ("fasta", "chip", "control", "out"):
        p.add_argument(name)
    p.add_argument("--bin", type=int, default=100_000)
    p.add_argument("--fold", type=float, default=2.0)
    p.add_argument("--min-count", type=int, default=10)
    p.add_argument("--min-bins", type=int, default=3)
    p.set_defaults(run=cenh3)
    args = parser.parse_args()
    args.run(args)


if __name__ == "__main__":
    main()
