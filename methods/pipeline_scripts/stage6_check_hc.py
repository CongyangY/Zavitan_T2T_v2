"""Audit the fused files against the polished chromosomes independently of T-CAR.

Run from 08_gene_tcar with the t2t_tools Python. Write the per-chromosome
summary only after all CDS, translation and supplement checks pass.
"""
from collections import Counter, defaultdict
import csv
import sys

import pysam
from Bio.Seq import Seq

prefix = "TdZav_T2T_v2.HC"
ref = pysam.FastaFile("../05_polish/Zavitan_T2T_v2.chr.fa")
genes, txs, cds = {}, {}, defaultdict(list)
counts = defaultdict(Counter)
intervals = defaultdict(list)


def check(ok, item):
    if not ok:
        raise ValueError(item)


with open(prefix+".gff3") as gff:
    for line in gff:
        if line.startswith("#"):
            continue
        chrom, track, kind, start, end, _, strand, phase, attrs = line.rstrip().split("\t")
        left, right = int(start)-1, int(end)
        attr = dict(kv.split("=", 1) for kv in attrs.split(";"))
        name = attr["ID"]
        check(0 <= left < right <= ref.get_reference_length(chrom), name)
        check(strand in ("+","-"), name)
        if kind == "gene":
            check(name not in genes and attr["tcar_tier"] in ("A","B"), name)
            genes[name] = (chrom, track, start, end, strand, attr["orig_id"])
            counts[chrom][track.split("+")[0]+"_"+attr["tcar_tier"]] += 1
        elif kind == "mRNA":
            check(name not in txs and name == attr["Parent"]+".1", name)
            txs[name] = (chrom, track, strand, left, right)
        elif kind == "CDS":
            tid = attr["Parent"]
            c, t, s, a, b = txs[tid]
            check((c,t,s) == (chrom,track,strand) and a <= left < right <= b, name)
            cds[tid].append((left, right, int(phase)))
            intervals[chrom].append((left,right,track.split("+")[0]))

check(set(counts) == set(ref.references) and len(counts) == 14, "chromosome set")
# Compare opposite tracks even on the reverse strand. Within-track overlaps are allowed.
for chrom, regions in intervals.items():
    ends = {"EviAnn":0, "Helixer":0}
    for a,b,source in sorted(regions):
        other = "EviAnn" if source == "Helixer" else "Helixer"
        check(ends[other] <= a, (chrom, a, b, "overlaps primary CDS"))
        ends[source] = max(ends[source], b)

seen = set()
with pysam.FastxFile(prefix+".cds.fa") as nt, pysam.FastxFile(prefix+".pep.fa") as aa, \
        open(prefix+".fusion_summary.tsv") as table:
    for row in csv.DictReader(table, delimiter="\t"):
        gid = row["gene_id"]
        tid = gid+".1"
        check(gid not in seen and genes[gid] == tuple(row[k] for k in
              ("chrom","track_source","start","end","strand","orig_gene_id")), gid)
        seen.add(gid)
        dna, pep = next(nt), next(aa)
        check(tid == dna.name == pep.name and len(pep.sequence) == int(row["pep_len"]), tid)
        chrom, source, strand, _, _ = txs[tid]
        parts = []
        length = 0
        for a,b,p in sorted(cds[tid], reverse=strand=="-"):
            check(p == (-length)%3, (tid,"phase"))
            fragment = Seq(ref.fetch(chrom, a, b).upper())
            parts.append(fragment.reverse_complement() if strand == "-" else fragment)
            length += b-a
        seq = Seq("").join(parts)
        check(seq == dna.sequence and seq.startswith("ATG") and seq.translate(cds=True) == pep.sequence, tid)
        check(length >= (90 if source.startswith("EviAnn") else 150), tid)
        counts[chrom]["genes"] += 1
        counts[chrom]["CDS_bp"] += length
        counts[chrom]["protein_aa"] += len(pep.sequence)
    check(next(nt,None) is None and next(aa,None) is None, "extra FASTA entries")
check(seen == set(genes) and len(seen) == len(txs) == len(cds), "inconsistent IDs")
keys = "genes EviAnn_A EviAnn_B Helixer_A Helixer_B CDS_bp protein_aa".split()
out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
out.writerow(["chrom",*keys])
for chrom in ref.references:
    out.writerow([chrom,*(counts[chrom][k] for k in keys)])
