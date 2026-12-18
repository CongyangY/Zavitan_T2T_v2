"""Validate exact core coverage and lift TRASH and TRF-mod calls to chromosomes."""
import csv
from collections import defaultdict
from pathlib import Path

STEM = "Zavitan_T2T_v2"
COMP = str.maketrans("ACGTRYMKSWBDHVN", "TGCAYRKMSWVHDBN")


def trf_rows(work, job):
    with (work/job.key/"calls.bed").open() as f:
        for line in f:
            if line == "No TRs found. Exiting...\n":
                continue
            fields = line.rstrip("\n").split("\t")
            chrom, a, b, period, copies, match, gaps, score, entropy, motif = fields
            a, b, p = job.left+int(a), job.left+int(b), int(period)
            if (chrom != job.ref.name or not job.left <= a < b <= job.right
                    or not 1 <= p <= 500 or int(score) < 30 or not motif):
                raise ValueError(f"{job.key}: invalid TRF record {line[:120]}")
            yield (a, b, p, *fields[4:])


def long_seams(work, jobs, halo):
    # A clipped left/right pair can have two different midpoints. Recover its
    # actual 10-column scores by rerunning TRF across just that array, never
    # adding scores/copy numbers from overlapping alignments.
    spans = defaultdict(list)
    for j in jobs:
        if j.tool != "TRF" or j.case.endswith("_seam"):
            continue
        for a, b, *_ in trf_rows(work, j):
            if b-a >= halo and (a < j.a < b or a < j.b < b):
                spans[j.case, j.ref].append((a, b))
    for (case, ref), ranges in spans.items():
        left = right = None
        for a, b in sorted(ranges):
            if right is not None and a <= right:
                right = max(right, b)
            else:
                if right is not None:
                    yield case, ref, left, right
                left, right = a, b
        yield case, ref, left, right


def trf_chrom(work, jobs, extra, bed, summary):
    ref = jobs[0].ref
    # Keep overlapping alternative periods in TRF's native BED. Union lengths
    # are calculated separately per bin and across all rows to avoid inflation.
    bins = {k: [0, 0, 0] for k in ("all", "1", "2-10", "11-99", "100-500")}
    pending = set()
    windows = sorted(jobs+extra, key=lambda j: j.left)
    for i, j in enumerate(windows):
        for row in trf_rows(work, j):
            a, b = row[:2]
            mid = (a+b)//2
            if j.a <= mid < j.b and (j in extra or not any(k.a <= mid < k.b for k in extra)):
                pending.add(row)
        cutoff = windows[i+1].left if i+1 < len(windows) else ref.end
        for row in sorted(pending):
            a, b, p = row[:3]
            if a >= cutoff:
                break
            pending.remove(row)
            print(ref.name, *row, sep="\t", file=bed)
            label = "1" if p == 1 else "2-10" if p <= 10 else "11-99" if p < 100 else "100-500"
            for key in ("all", label):
                n, bp, end = bins[key]
                bins[key] = [n+1, bp+max(0, b-max(a, end)), max(b, end)]
    for key, (n, bp, _) in bins.items():
        print(ref.name, key, n, bp, ref.end-ref.begin, sep="\t", file=summary)
    return bins["all"][0]


def read_regions(path, j):
    # str_sub(DNA.sequence,start,end) is 1-based inclusive. TRASH's first
    # region can start at 0, which stringr treats as position 1.
    files = list(path.glob("Regions_*.csv"))
    if not files:
        if any(path.glob("Repeats_*.csv")):
            raise ValueError(f"{j.key}: monomers without regions")
        return
    regions_file, = files
    monomers = {}
    for p in path.glob("Repeats_*.csv"):
        _, start, end = p.stem.rsplit("_", 2)
        monomers[int(float(start)), int(float(end))] = p
    with regions_file.open() as f:
        regions = sorted(csv.DictReader(f), key=lambda r: int(float(r["start"])))
    for r in regions:
        start, end = int(float(r["start"])), int(float(r["end"]))
        a, b = j.left+max(1, start)-1, j.left+end
        if r["name"] != j.ref.name or not j.left <= a < b <= j.right:
            raise ValueError(f"{j.key}: invalid region {a}-{b}")
        hits = monomers.pop((start, end), None)
        if bool(hits) != (int(r["repeats.identified"]) > 0):
            raise ValueError(f"{j.key}: inconsistent TRASH raw output {a}-{b}")
        if a < j.b and b > j.a:
            yield a, b, r, hits
    if monomers:
        raise ValueError(f"{j.key}: unassigned monomer files: {monomers}")


def trash_chrom(work, jobs, mono, gff, regions, bed):
    chrom = jobs[0].ref.name
    total = 0
    arrays = []
    for j in jobs:
        seq = j.ref.fetch(j.left, j.right).decode("ascii")
        rows = {}
        for a, b, raw, hits in read_regions(work/j.key, j):
            # Join only the two sides of the same boundary-crossing array.
            # For joined regions retain consensus/score from the longest piece.
            lo, hi = max(a, j.a), min(b, j.b)
            period = raw["most.freq.value.N"]
            if (arrays and a < j.a < b and arrays[-1]["right"] > j.a
                    and arrays[-1]["end"] == j.a and arrays[-1]["period"] == period):
                arr = arrays[-1]
                arr.update(end=hi, right=b, parts=arr["parts"]+1)
                if hi-lo > arr["length"]:
                    arr.update(length=hi-lo, raw=raw)
            else:
                arr = dict(id=f"{chrom}.array{len(arrays)+1}", start=lo, end=hi, right=b,
                           length=hi-lo, period=period, raw=raw, parts=1, count=0)
                arrays.append(arr)
            if not hits:
                continue
            count = 0
            with hits.open() as f:
                for m in csv.DictReader(f):
                    count += 1
                    x = a+int(m["start"])-1
                    y = a+int(m["end"])
                    strand = m["strand"]
                    dna = seq[x-j.left:y-j.left]
                    if strand == "-":
                        dna = dna.translate(COMP)[::-1]
                    if (not a <= x < y <= b or strand not in ("+", "-")
                            or y-x != int(m["width"]) or dna != m["seq"]):
                        raise ValueError(f"{j.key}: monomer sequence mismatch {x}-{y} {strand}")
                    if j.a <= (x+y)//2 < j.b:
                        rows.setdefault((x, y, strand), (dna, arr))
            if count != int(raw["repeats.identified"]):
                raise ValueError(f"{j.key}: incomplete monomer table {hits}")
        for (x, y, strand), (dna, arr) in sorted(rows.items()):
            total += 1
            arr["count"] += 1
            mono.writerow([x+1, y, y-x, dna, strand, arr["raw"]["class"], arr["id"], chrom])
            attr = f"ID={chrom}.monomer{total};region_name={arr['id']};period={arr['period']}"
            print(chrom, "TRASH", "satellite_DNA", x+1, y, ".", strand, ".", attr, sep="\t", file=gff)
    for arr in arrays:
        raw = arr["raw"]
        regions.writerow([arr["id"], chrom, arr["start"]+1, arr["end"], raw["ave.score"],
                          arr["period"], raw["consensus.primary"], raw["class"],
                          raw["consensus.secondary"], arr["count"], arr["parts"]])
        print(chrom, arr["start"], arr["end"], arr["id"], arr["period"], arr["count"], sep="\t", file=bed)
    return total


def merge(out, case, tool, refs, leaves, extra=()):
    dest = out/case/(tool+"_out")
    dest.mkdir(parents=True, exist_ok=True)
    coverage = []
    with (dest/"chunk_audit.tsv").open("w") as part, (out/"chunk_audit.tsv").open() as audit:
        part.write(next(audit))
        for line in audit:
            c, t, _ = line.split("\t", 2)
            if t == tool and c in (case, case+"_seam"):
                part.write(line)
    work = out/"work"
    with (dest/"coverage.tsv").open("w") as cov:
        print("chrom", "start0", "end0", "covered_bp", "leaves", "records", sep="\t", file=cov)
        for name, ref in refs.items():
            jobs = sorted((j for j in leaves if j.ref == ref), key=lambda j: j.a)
            if case == "split" and not jobs:
                continue
            cursor = ref.begin
            for j in jobs:
                if cursor != j.a or j.b <= j.a:
                    raise ValueError(f"{j.key}: gap or repeated bases at {cursor}")
                cursor = j.b
            if cursor != ref.end:
                raise ValueError(f"{name}: incomplete {tool} at {cursor}")
            coverage.append((ref, jobs))
        if tool == "TRASH":
            with ((dest/f"all.repeats.from.{STEM}.chr.fa.csv").open("w") as m,
                  (dest/f"TRASH_{STEM}.chr.fa.gff3").open("w") as g,
                  (dest/f"Summary.of.repetitive.regions.{STEM}.chr.fa.csv").open("w") as r,
                  (dest/f"{STEM}.regions.bed").open("w") as b):
                mono, regions = (csv.writer(f, lineterminator="\n") for f in (m, r))
                mono.writerow("start end width seq strand class region.name seq.name".split())
                regions.writerow(("region.name name start end representative.ave.score most.freq.value.N "
                                  "consensus.primary class consensus.secondary repeats.identified parts").split())
                print("##gff-version 3", file=g)
                for ref, jobs in coverage:
                    n = trash_chrom(work, jobs, mono, g, regions, b)
                    print(ref.name, ref.begin, ref.end, ref.end-ref.begin, len(jobs), n, sep="\t", file=cov)
        else:
            with ((dest/f"{STEM}.trf.bed").open("w") as b,
                  (dest/f"{STEM}.trf_summary.tsv").open("w") as summary):
                print("chrom", "period_bp", "calls", "union_bp", "input_bp", sep="\t", file=summary)
                for ref, jobs in coverage:
                    seams = [j for j in extra if j.ref == ref]
                    n = trf_chrom(work, jobs, seams, b, summary)
                    print(ref.name, ref.begin, ref.end, ref.end-ref.begin, len(jobs), n, sep="\t", file=cov)
    print("merged", case, tool, len(coverage), "sequences", sum(r.end-r.begin for r, _ in coverage), "bp")
