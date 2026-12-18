#!/usr/bin/env python3
"""Compute comparable structural, anchoring, repeat, depth and genetic-map summaries."""
import argparse
import re
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

from rye_stage_io import Bed, CHROMS, Fasta, assembly_chromosomes, canonical_chrom
from rye_stage_io import merge_intervals, read_paf, read_table, write_table
from stage3_sunk_graph_scaffold import rho
from stage4_local_gapfill import n_runs

SATELLITES = ("pSc119.2", "45S_rDNA", "5S_rDNA", "CentT566", "GAA_sat", "TaiI")


def n50(lengths):
    remaining = sum(lengths)
    total = 0
    for length in sorted(lengths, reverse=True):
        total += length
        if 2 * total >= remaining:
            return length
    return 0


def metrics_file(path, values):
    write_table(path, ("metric", "value", "unit"),
                [(name, value, unit) for name, (value, unit) in values.items()])


def repeat_regions(path):
    regions = defaultdict(list)
    with open(path) as handle:
        for row in handle:
            seq, a, b, family = row.split()
            if family in SATELLITES:
                regions[seq, family].append((int(a), int(b)))
    return {key: merge_intervals(values) for key, values in regions.items()}


def repeat_metrics(fasta, regions, chromosomes, end_span):
    counts = defaultdict(Counter)
    for (seq, family), intervals in regions.items():
        length = fasta.records[seq][0]
        distal = merge_intervals(((0, min(length, end_span)), (max(0, length-end_span), length)))
        for a, b in intervals:
            if not 0 <= a < b <= length:
                raise ValueError(f"Repeat annotation outside {seq}: {a}-{b}")
            chrom = canonical_chrom(seq)
            if chrom in chromosomes:
                counts[family]["anchored_bp"] += b - a
                counts[family]["distal_bp"] += sum(max(0, min(b, end)-max(a, start)) for start, end in distal)
                counts[family][chrom] += b - a
            else:
                counts[family]["unplaced_bp"] += b - a
    return counts


def end_interpretation(fasta, chrom, seq, span, min_repeats, terminal_distance):
    if seq is None:
        return [(chrom, side, motif, 0, "", "missing_chromosome")
                for side, motif in (("left", "CCCTAAA"), ("right", "TTTAGGG"))]
    size = fasta.records[seq][0]
    rows = []
    for side, motif in (("left", "CCCTAAA"), ("right", "TTTAGGG")):
        bounds = (0, min(span, size)) if side == "left" else (max(0, size-span), size)
        segment = fasta.fetch(seq, *bounds)
        matches = [(len(m[0]) // 7, m.start() if side == "left" else len(segment) - m.end())
                   for m in re.finditer(f"(?:{motif})+", segment)]
        qualifying = [(count, distance) for count, distance in matches if count >= min_repeats]
        count, distance = (min(qualifying, key=lambda x: (x[1], -x[0])) if qualifying else
                           max(matches, default=(0, None), key=lambda x: x[0]))
        status = "terminal" if count >= min_repeats and distance <= terminal_distance else "absent_at_end"
        rows.append((chrom, side, motif, count, distance if distance is not None else "", status))
    return rows


def marker_placements(args, chromosomes):
    metadata = {row["marker_id"]: (row["chromosome"], float(row["cm"]), row["platform_flank"])
                for row in read_table(args.markers)}
    hits = defaultdict(list)
    for p in read_paf(args.paf):
        if p.query in metadata and p.qend - p.qstart >= 0.8 * p.qlen and p.identity >= 0.85:
            hits[p.query].append(p)
    placements, rows = defaultdict(list), []
    counts = Counter()
    for marker, (chrom, cm, flank) in metadata.items():
        counts["map_markers"] += 1
        counts["map_with_probes"] += flank != "NA"
        candidates = sorted(hits[marker], key=lambda p: (p.matches, p.mapq), reverse=True)
        if not candidates:
            continue
        top = candidates[0]
        if top.mapq < args.marker_mapq or (len(candidates) > 1 and candidates[1].matches >= top.matches*0.95):
            continue
        physical = (top.start + top.end) // 2
        match = top.target == chromosomes.get(chrom)
        rows.append((marker, chrom, cm, top.target, physical, top.mapq, "same_chr" if match else "different_seq"))
        counts["map_unique_hits"] += 1
        counts["map_same_chr_hits"] += match
        if match:
            placements[chrom].append((cm, physical))
    write_table(Path(args.output) / "marey_marker_placements.tsv",
                ("marker", "lo7_chromosome", "cm", "assembly_seq", "bp", "mapq", "status"), rows)
    return placements, counts


def marey_plot(path, collapsed):
    width, height = 960, 1140
    with open(path, "w") as svg:
        print(f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
              f'viewBox="0 0 {width} {height}">', file=svg)
        print('<rect width="100%" height="100%" fill="white"/>', file=svg)
        print('<g font-family="sans-serif" font-size="12" fill="#17252b">', file=svg)
        print('<text x="480" y="25" text-anchor="middle" font-size="18">Zavitan Collinearity Map (chr1A-chr7B)</text>', file=svg)
        print(f'<text x="480" y="{height-12}" text-anchor="middle">Assembly position (Mb)</text>', file=svg)
        print(f'<text x="14" y="{height//2}" text-anchor="middle" transform="rotate(-90 14 {height//2})">Reference position (Mb)</text>',
              file=svg)
        for i, chrom in enumerate(CHROMS):
            origin_x, origin_y = 60 + (i % 4) * 230, 255 + (i // 4) * 260
            pts = collapsed.get(chrom, [])
            max_x = max((bp for _, bp in pts), default=0) or 1
            max_y = max((cm for cm, _ in pts), default=0) or 1
            print(f'<path d="M{origin_x} {origin_y-180}V{origin_y}h190" fill="none" stroke="#17252b"/>'
                  f'<text x="{origin_x}" y="{origin_y-192}">{chrom}</text>'
                  f'<text x="{origin_x+190}" y="{origin_y+16}" text-anchor="end">{max_x/1e6:.2f}</text>'
                  f'<text x="{origin_x-4}" y="{origin_y-180}" text-anchor="end">{max_y:.0f}</text>', file=svg)
            if pts:
                dots = " ".join(f"{origin_x+190*bp/max_x:.2f},{origin_y-180*cm/max_y:.2f}" for cm, bp in pts)
                print(f'<polyline points="{dots}" fill="none" stroke="#146d85" stroke-width="1.4"/>', file=svg)
        print("</g></svg>", file=svg)


def marey(args, chromosomes, centromeres):
    placements, counts = marker_placements(args, chromosomes)
    audit, collapsed = [], {}
    for chrom in CHROMS:
        boundaries = centromeres.get(chrom)
        for arm in ("whole", "left", "right"):
            bins = defaultdict(list)
            positions = placements[chrom] if arm == "whole" or boundaries else []
            for cm, bp in positions:
                if arm == "whole" or arm == "left" and bp < boundaries[0] or arm == "right" and bp >= boundaries[1]:
                    bins[cm].append(bp)
            by_cm = sorted((cm, median(physical)) for cm, physical in bins.items())
            if arm == "whole":
                collapsed[chrom] = by_cm
            value = rho(*zip(*by_cm)) if len(by_cm) >= args.min_map_loci else None
            status = "single_cenh3_peak_required" if arm != "whole" and not boundaries else "insufficient_loci"
            if value is not None:
                status = "ascending" if value >= 0.7 else "descending" if value <= -0.7 else "mixed"
            audit.append((chrom, arm, sum(map(len, bins.values())), len(bins),
                          value if value is not None else "NA", status))
    write_table(Path(args.output) / "marey_arm_summary.tsv",
                ("chromosome", "arm", "markers", "distinct_cm", "spearman_rho", "status"), audit)
    marey_plot(Path(args.output) / "marey.svg", collapsed)
    return counts, audit


def structure(args):
    fasta = Fasta(args.fasta)
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    lengths = fasta.lengths()
    chromosomes = assembly_chromosomes(fasta)
    anchored = sum(lengths[seq] for seq in chromosomes.values())
    total = sum(lengths.values())
    gaps, components = [], []
    for seq, length in lengths.items():
        previous = 0
        for start, end in n_runs(fasta, seq):
            gaps.append((seq, start, end, end-start))
            if start > previous:
                components.append(start - previous)
            previous = end
        if length > previous:
            components.append(length - previous)
    write_table(out / "n_gaps.tsv", ("seq", "start", "end", "bp"), gaps)
    telomeres = [row for chrom in CHROMS for row in
                 end_interpretation(fasta, chrom, chromosomes.get(chrom), args.telomere_scan,
                                    args.min_telo, args.telo_distance)]
    write_table(out / "telomeres.tsv", ("chromosome", "end", "motif", "repeat_count", "distance_bp", "status"),
                telomeres)
    repeats = repeat_metrics(fasta, repeat_regions(args.repeats), chromosomes, args.end_span)
    repeat_cols = ("anchored_bp", "distal_bp", "unplaced_bp", *CHROMS)
    write_table(out / "repeat_partition.tsv", ("family", *repeat_cols, "anchored_fraction"),
                [(family, *(repeats[family][k] for k in repeat_cols),
                  repeats[family]["anchored_bp"] / (repeats[family]["anchored_bp"]+repeats[family]["unplaced_bp"])
                  if repeats[family]["anchored_bp"]+repeats[family]["unplaced_bp"] else "NA")
                 for family in SATELLITES])
    centromeres = {r["chromosome"]: (int(r["start"]), int(r["end"]))
                   for r in read_table(args.cenh3) if r["status"] == "single"}
    map_counts, arms = marey(args, chromosomes, centromeres)
    gap_free_chrs = sum(
        1 for chrom in CHROMS
        if chrom in chromosomes and not any(True for _ in n_runs(fasta, chromosomes[chrom]))
    )
    values = {
        "total_bp": (total, "bp"),
        "contig_N50": (n50(components), "bp"),
        "scaffold_N50": (n50(list(lengths.values())), "bp"),
        "anchored_bp": (anchored, "bp"),
        "unplaced_bp": (total-anchored, "bp"),
        "anchored_fraction": (anchored / total, "fraction"),
        "gap_free_T2T_chromosomes": (gap_free_chrs, f"/{len(CHROMS)}"),
        "gap_count": (len(gaps), "N-runs"),
        "gap_bp": (sum(row[3] for row in gaps), "bp"),
        "terminal_telomeres": (sum(row[-1] == "terminal" for row in telomeres), f"/{2*len(CHROMS)}"),
        "single_CENH3_chromosomes": (len(centromeres), f"/{len(CHROMS)}"),
    }
    for family in SATELLITES:
        summary = repeats[family]
        for field in repeat_cols[:3]:
            values[f"{family}.{field}"] = (summary[field], "bp")
    for key, value in map_counts.items():
        values[key] = (value, "markers")
    for chrom, arm, _, _, correlation, _ in arms:
        values[f"Marey.{chrom}.{arm}"] = (correlation, "Spearman_rho")
    metrics_file(out / "assembly_metrics.tsv", values)


def depth_bed(args):
    fasta = Fasta(args.fasta)
    chromosomes = assembly_chromosomes(fasta)
    repeats = repeat_regions(args.repeats)
    sunk = Bed(args.sunk)
    rows = []
    for chromosome, seq in chromosomes.items():
        length = fasta.records[seq][0]
        ends = merge_intervals(((0, min(args.end_span, length)), (max(0, length-args.end_span), length)))
        chromosome_repeats = []
        for family in SATELLITES:
            for start, end in repeats.get((seq, family), []):
                chromosome_repeats.append((start, end))
                for a, b in ends:
                    lo, hi = max(a, start), min(b, end)
                    if hi - lo >= args.min_array:
                        rows.append((seq, lo, hi, family))
        exclusion = merge_intervals([*chromosome_repeats, *ends])
        for start in range(0, length, args.step):
            end = min(start + args.control_span, length)
            if end - start < args.control_span or any(a < end and b > start for a, b in exclusion):
                continue
            if sunk.overlap(seq, start, end) >= 0.8 * (end-start):
                rows.append((seq, start, end, "unique_control"))
    for row in sorted(rows):
        print(*row, sep="\t")


def depth(args):
    def load(path):
        with open(path) as handle:
            return {(seq, int(a), int(b), kind): int(value) / (int(b)-int(a))
                    for seq, a, b, kind, value in map(str.split, handle)}
    all_reads, unique = load(args.all_depth), load(args.unique_depth)
    if all_reads.keys() != unique.keys():
        raise ValueError("All-read and unique read summaries represent different windows")
    controls = [value for key, value in unique.items() if key[3] == "unique_control"]
    baseline = median(controls) if controls else 0
    audit, counts = [], Counter()
    for key, all_value in all_reads.items():
        if key[3] == "unique_control":
            continue
        unique_value = unique[key]
        status = "insufficient_unique_depth" if not baseline or unique_value < 0.6 * all_value else "within_range"
        ratio = unique_value / baseline if baseline else None
        if status == "within_range":
            if ratio >= 1.75:
                status = "collapse_candidate"
            elif ratio <= 0.5:
                status = "expansion_candidate"
        audit.append((*key, all_value, unique_value, baseline, ratio if ratio is not None else "NA", status))
        counts[status] += 1
    write_table(args.out, ("seq", "start", "end", "family", "all_mean_depth", "unique_mean_depth",
                           "baseline_unique_depth", "unique_depth_ratio", "status"), audit)
    metrics_file(args.metrics, {f"depth.{label}": (counts[label], "arrays") for label in (
        "collapse_candidate", "expansion_candidate", "insufficient_unique_depth", "within_range")})


def first_report(directory, pattern):
    hits = sorted(Path(directory).rglob(pattern))
    if len(hits) != 1:
        raise ValueError(f"Expected one {pattern} in {directory}, found {len(hits)}")
    return hits[0]


def external_metrics(args):
    report = first_report(args.craq, "*_final.Report")
    lines = [line.split() for line in report.read_text().splitlines() if line.strip()]
    values = {}
    for fields in lines:
        if fields[0].lower() in {"total", "whole", "genome", "assembly", "all", "overall"}:
            try:
                values["CRAQ.R-AQI"] = (float(fields[-2]), "score")
                values["CRAQ.S-AQI"] = (float(fields[-1]), "score")
            except (ValueError, IndexError):
                continue
    if not values:
        raise ValueError(f"No whole-genome AQI row recognized in {report}")
    completeness = first_report(args.merqury, "*.completeness.stats")
    qv = completeness.with_name(completeness.name.removesuffix(".completeness.stats") + ".qv")
    qv_rows = [line.split() for line in qv.read_text().splitlines() if line.strip()]
    comp_rows = [line.split() for line in completeness.read_text().splitlines() if line.strip()]
    if len(qv_rows) != 1 or len(comp_rows) != 1:
        raise ValueError("Expected one assembly per Merqury run")
    values["Merqury.QV"] = (qv_rows[0][3], "Phred")
    values["Merqury.completeness"] = (comp_rows[0][-1], "%")
    busco = Path(args.compleasm) / "poales_odb10" / "summary.txt"
    if not busco.is_file():
        busco = Path(args.compleasm) / "summary.txt"
    for pattern, label in (("S", "single"), ("D", "duplicated"), ("F", "fragmented"), ("M", "missing")):
        match = re.search(rf"(?m)^{pattern}\s*:\s*([\d.]+)%", busco.read_text())
        if not match:
            raise ValueError(f"{busco}: missing {pattern} BUSCO count")
        values[f"Compleasm.{label}"] = (match[1], "%")
    values["Compleasm.complete"] = (float(values["Compleasm.single"][0]) +
                                     float(values["Compleasm.duplicated"][0]), "%")
    metrics_file(args.out, values)


def benchmark(args):
    datasets = defaultdict(dict)
    units = {}
    for dataset, file in args.metrics:
        for row in read_table(file):
            name, value, unit = row["metric"], row["value"], row["unit"]
            if name in datasets[dataset] or name in units and unit != units[name]:
                raise ValueError(f"Inconsistent benchmark metric {dataset}/{name}")
            datasets[dataset][name] = value
            units[name] = unit
    write_table(args.out, ("metric", "unit", *datasets),
                [(name, unit, *(values.get(name, "NA") for values in datasets.values()))
                 for name, unit in units.items()])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(required=True)
    sp = sub.add_parser("structure")
    for name in ("fasta", "repeats", "cenh3", "markers", "paf", "output"):
        sp.add_argument(name)
    sp.add_argument("--telomere-scan", type=int, default=100_000)
    sp.add_argument("--min-telo", type=int, default=10)
    sp.add_argument("--telo-distance", type=int, default=1_000)
    sp.add_argument("--end-span", type=int, default=5_000_000)
    sp.add_argument("--marker-mapq", type=int, default=30)
    sp.add_argument("--min-map-loci", type=int, default=5)
    sp.set_defaults(run=structure)
    sp = sub.add_parser("depth-bed")
    for name in ("fasta", "repeats", "sunk"):
        sp.add_argument(name)
    sp.add_argument("--end-span", type=int, default=5_000_000)
    sp.add_argument("--step", type=int, default=5_000_000)
    sp.add_argument("--control-span", type=int, default=50_000)
    sp.add_argument("--min-array", type=int, default=1_000)
    sp.set_defaults(run=depth_bed)
    sp = sub.add_parser("depth")
    for name in ("all_depth", "unique_depth", "out", "metrics"):
        sp.add_argument(name)
    sp.set_defaults(run=depth)
    sp = sub.add_parser("external")
    for name in ("craq", "merqury", "compleasm", "out"):
        sp.add_argument(name)
    sp.set_defaults(run=external_metrics)
    sp = sub.add_parser("benchmark")
    sp.add_argument("out")
    sp.add_argument("--metrics", nargs=2, metavar=("ASSEMBLY", "TSV"), action="append", required=True)
    sp.set_defaults(run=benchmark)
    args = p.parse_args()
    args.run(args)


if __name__ == "__main__":
    main()
