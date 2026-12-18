#!/usr/bin/env python3
"""Read-only empirical bridge probe on Server 51 across Option A (3 pure hifiasm assemblies)
plus diagnostic-only check on pre-existing 2025 verkko/assembly.fasta (never integrated)."""
import glob
import os
import re
import shutil
import subprocess
from collections import defaultdict

WORK = "/srv/zavitan/ssd/Zavitan_T2T_v2_v5_gapclose"
FLANKS = f"{WORK}/all360_flanks_50k.fa"
MERGE = "/srv/zavitan/input/raw/merge"
MM2 = shutil.which("minimap2") or next(
    iter(sorted(glob.glob("/srv/zavitan/tools/mambaforge/envs/*/bin/minimap2"))
         + sorted(glob.glob("/srv/zavitan/tools/mambaforge/bin/minimap2"))),
    "minimap2",
)

DONORS = [
    ("OptionA_hifi_ont", f"{MERGE}/hifi_ont.fa"),
    ("OptionA_hifi_hic", f"{MERGE}/hifi_hic.fa"),
    ("OptionA_hifi_only", f"{MERGE}/hifi.fa"),
    ("DIAG_ONLY_verkko2025", f"{MERGE}/verkko.fa"),
]

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def load_subset_seqs(fasta_path, needed_names):
    out = {}
    if not needed_names:
        return out
    cur = None
    buf = []
    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                if cur in needed_names:
                    out[cur] = "".join(buf)
                    if len(out) == len(needed_names):
                        return out
                cur = line[1:].split()[0]
                buf = [] if cur in needed_names else None
            elif buf is not None:
                buf.append(line.strip().upper())
    if cur in needed_names and cur not in out:
        out[cur] = "".join(buf)
    return out


bridges_by_src = defaultdict(dict)

for label, dpath in DONORS:
    paf_path = f"{WORK}/{label}.paf"
    print(f"[probe-51] Mapping 360 gap flanks to {label} ({dpath})...", flush=True)
    with open(paf_path, "w") as out_paf:
        subprocess.run(
            [MM2, "-x", "asm5", "-c", "-I", "16G", "-N", "30", "-t", "64", dpath, FLANKS],
            stdout=out_paf, stderr=subprocess.DEVNULL, check=True
        )
    by_gt = defaultdict(lambda: {"L": [], "R": []})
    with open(paf_path) as f:
        for line in f:
            c = line.rstrip("\n").split("\t", 12)
            qn, ql, qs, qe, st, tn, tl, ts, te, ma, bl = (
                c[0], int(c[1]), int(c[2]), int(c[3]), c[4],
                c[5], int(c[6]), int(c[7]), int(c[8]), int(c[9]), int(c[10])
            )
            ident = ma / max(1, bl)
            aln = qe - qs
            if ident < 0.990 or aln < 10_000:
                continue
            gid, side = qn.rsplit("__", 1)
            clip = (ql - qe) if side == "L" else qs
            if clip > 25_000:
                continue
            # Oriented donor coordinates
            ots, ote = (ts, te) if st == "+" else (tl - te, tl - ts)
            pos = ote if side == "L" else ots
            by_gt[gid, tn, st][side].append((pos, clip, ident, aln, tl))

    cand_per_gap = defaultdict(list)
    need_contigs = set()
    for (gid, tn, st), sides in by_gt.items():
        if not sides["L"] or not sides["R"]:
            continue
        for x, lt, lid, la, tl in sides["L"]:
            for y, rt, rid, ra, _ in sides["R"]:
                net = y - x - lt - rt
                if -35_000 <= net <= 450_000:
                    sc = (round(min(lid, rid), 4), min(la, ra) - (lt + rt))
                    cand_per_gap[gid].append((sc, tn, st, x, y, lt, rt, tl))
                    need_contigs.add(tn)

    seqs = load_subset_seqs(dpath, need_contigs)
    valid_cnt = 0
    n_rejected = 0
    for gid, cands in cand_per_gap.items():
        cands.sort(key=lambda z: z[0], reverse=True)
        for sc, tn, st, x, y, lt, rt, tl in cands:
            raw = seqs[tn]
            lo, hi = min(x, y), max(x, y)
            sub = raw[lo:hi] if st == "+" else rc(raw[tl - hi:tl - lo])
            if not re.fullmatch(r"[ACGT]*", sub):
                n_rejected += 1
                continue
            bridges_by_src[label][gid] = (sc, tn, st, x, y, lt, rt, len(sub) if y >= x else -(x - y))
            valid_cnt += 1
            break
    print(f"[probe-51] {label}: N-free valid bridges = {valid_cnt} / 360 (rejected_with_Ns = {n_rejected})", flush=True)

optA_union = set()
for lb in ("OptionA_hifi_ont", "OptionA_hifi_hic", "OptionA_hifi_only"):
    optA_union |= set(bridges_by_src[lb])
vk_set = set(bridges_by_src["DIAG_ONLY_verkko2025"])

print(f"\n=== SUMMARY ACROSS ALL 360 PRE-GAPFILL GAPS ===", flush=True)
print(f"Option A (3 pure hifiasm union): {len(optA_union)} gaps", flush=True)
print(f"Diagnostic Verkko 2025 (N-free): {len(vk_set)} gaps (Verkko-exclusive beyond Option A: {len(vk_set - optA_union)})", flush=True)

with open(f"{WORK}/donor_probe_results.tsv", "w") as out_f:
    out_f.write("source\tgid\tdonor_contig\tstrand\tx\ty\tlt\trt\tspan_bp\tmin_ident\n")
    for lb, d in bridges_by_src.items():
        for gid, (sc, tn, st, x, y, lt, rt, sp) in sorted(d.items()):
            out_f.write(f"{lb}\t{gid}\t{tn}\t{st}\t{x}\t{y}\t{lt}\t{rt}\t{sp}\t{sc[0]}\n")

# Highlight key A-subgenome gaps (especially chr5A, chr6A, chr7A, chr3A, chr2A, chr4A)
print("\n=== A-SUBGENOME HITS (Option A vs Diagnostic Verkko) ===", flush=True)
all_a = sorted({g for d in bridges_by_src.values() for g in d if g.split("__")[0].endswith("A")})
for g in all_a:
    tags = []
    for lb, _ in DONORS:
        if g in bridges_by_src[lb]:
            b = bridges_by_src[lb][g]
            tags.append(f"{lb}({b[1]}:span={b[7]},lt={b[5]},rt={b[6]},id={b[0][0]})")
    print(f"  {g}: " + " | ".join(tags), flush=True)
