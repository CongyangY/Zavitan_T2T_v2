#!/usr/bin/env python3
"""Extract N-free oriented patch/overlap sequences ONLY from Option A (3 pure hifiasm assemblies)
on Server 51 based on donor_probe_results.tsv. Zero sequence is ever extracted from Verkko."""
from collections import defaultdict

WORK = "/srv/zavitan/ssd/Zavitan_T2T_v2_v5_gapclose"
MERGE = "/srv/zavitan/input/raw/merge"
PATHS = {
    "OptionA_hifi_ont": f"{MERGE}/hifi_ont.fa",
    "OptionA_hifi_hic": f"{MERGE}/hifi_hic.fa",
    "OptionA_hifi_only": f"{MERGE}/hifi.fa",
}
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


rows_by_src = defaultdict(list)
with open(f"{WORK}/donor_probe_results.tsv") as f:
    header = f.readline().rstrip("\n").split("\t")
    for line in f:
        vals = dict(zip(header, line.rstrip("\n").split("\t")))
        src = vals["source"]
        if src in PATHS:
            rows_by_src[src].append(vals)

written = 0
with open(f"{WORK}/option_a_patches.fa", "w") as out_fa:
    for src, rows in rows_by_src.items():
        needed = {r["donor_contig"] for r in rows}
        print(f"[extract-optA] Loading {len(needed)} donor contigs from {src}...", flush=True)
        seqs = load_subset_seqs(PATHS[src], needed)
        for r in rows:
            raw = seqs[r["donor_contig"]]
            tl = len(raw)
            x, y = int(r["x"]), int(r["y"])
            lo, hi = min(x, y), max(x, y)
            st = r["strand"]
            sub = raw[lo:hi] if st == "+" else rc(raw[tl - hi:tl - lo])
            assert "N" not in sub, f"Unexpected N in {src} {r['gid']}"
            rec_id = f"{src}__{r['gid']}"
            out_fa.write(f">{rec_id} contig={r['donor_contig']} strand={st} x={x} y={y} lt={r['lt']} rt={r['rt']} span={r['span_bp']} ident={r['min_ident']}\n")
            for i in range(0, max(1, len(sub)), 80):
                out_fa.write(sub[i:i + 80] + "\n")
            written += 1

print(f"[extract-optA] Done: wrote {written} pure-hifiasm Option A bridge records to {WORK}/option_a_patches.fa", flush=True)
