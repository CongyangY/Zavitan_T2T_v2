"""Combine whole-chromosome RepeatMasker runs. Input coordinates are already global."""
from datetime import date
from itertools import zip_longest
from pathlib import Path
import re
import sys

out = Path(sys.argv[1])
lengths = {f[0]: int(f[1]) for f in map(str.split, open(sys.argv[2]))}
total = sum(lengths.values())
masked = ungapped = gc = 0
tables = []
row = re.compile(r"^(.+?)\s+(\d+)\s+(\d+) bp\s+[\d.]+ %\s*$")
inter = re.compile(r"^Total interspersed repeats:\s+(\d+) bp")
last_id = re.compile(r"(\d+)(\s*\*?\s*)$")
with (out/"HiTE.out.tmp").open("w") as tab, (out/"HiTE.gff.tmp").open("w") as gff:
    print("##gff-version 2", "##date "+str(date.today()),
          "##sequence-region Zavitan_T2T_v2.chr.fa", sep="\n", file=gff)
    offset = 0
    for ch, length in lengths.items():
        folder = out/"shards"/ch
        table = (folder/"HiTE.fa.tbl").read_text()
        size, clean = map(int, re.search(r"total length:\s+(\d+) bp\s+\(\s*(\d+) bp", table).groups())
        if size != length:
            raise ValueError(f"{ch} length {size} != {length}")
        ungapped += clean
        gc += clean * float(re.search(r"GC level:\s+([\d.]+)", table)[1])
        masked += int(re.search(r"bases masked:\s+(\d+)", table)[1])
        tables.append(table.splitlines())
        highest = 0
        with (folder/"HiTE.fa.out").open() as t, (folder/"HiTE.fa.out.gff").open() as g:
            for _ in range(3):
                line = next(t)
                if not offset:
                    tab.write(line)
            annotations = (r for r in g if r.strip() and not r.startswith("#"))
            for line, feature in zip_longest((s for s in t if s.strip()), annotations):
                f, v = line.split(), feature.rstrip().split("\t")
                if (f[4] != ch or v[0] != ch or v[3:5] != f[5:7]
                        or v[6] != ("-" if f[8] == "C" else f[8])
                        or not 1 <= int(f[5]) <= int(f[6]) <= length):
                    raise ValueError((line, feature))
                ident = int(f[14])
                highest = max(highest, ident)
                match = last_id.search(line)
                tab.write(line[:match.start()] + str(offset + ident) + match[2])
                v[2] = "similarity"
                # Preserve GFF2 Target and supply the family for T-CAR, even for anonymous motifs.
                v[8] = re.sub(r"^ID=[^;]+;", "", v[8]) + '; Classification "' + f[10] + '"'
                print(*v, sep="\t", file=gff)
        if not highest:
            raise ValueError(f"empty RepeatMasker output for {ch}")
        offset += highest

with (out/"HiTE.tbl.tmp").open("w") as dest:
    for lines in zip_longest(*tables):
        line = lines[0]
        if line.startswith("sequences:"):
            line = f"sequences: {len(lengths):13d}"
        elif line.startswith("total length:"):
            line = f"total length: {total:10d} bp  ({ungapped} bp excl N/X-runs)"
        elif line.startswith("GC level:"):
            line = f"GC level: {gc/ungapped:13.2f} %"
        elif line.startswith("bases masked:"):
            line = f"bases masked: {masked:10d} bp ({masked*100/total:6.2f} %)"
        elif row.match(line):
            items = [row.fullmatch(s) for s in lines]
            label = items[0][1]
            if any(m[1] != label for m in items):
                raise ValueError(lines)
            count, bp = (sum(int(m[k]) for m in items) for k in (2,3))
            line = f"{label:<19} {count:9d} {bp:12d} bp {bp*100/total:7.2f} %"
        elif inter.match(line):
            bp = sum(int(inter.match(s)[1]) for s in lines)
            line = f"Total interspersed repeats: {bp:12d} bp {bp*100/total:7.2f} %"
        print(line, file=dest)
for ext in ("out","gff","tbl"):
    (out/f"HiTE.{ext}.tmp").replace(out/f"HiTE.{ext}")
print(f"{len(lengths)} chromosomes, {total} bp, {masked} masked")
