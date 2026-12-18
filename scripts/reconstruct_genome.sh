#!/usr/bin/env bash
# Supply the downloaded release assets and a separate writable output directory.
set -euo pipefail
python3 - "${1:-.}" "${2:-reconstructed}" <<'PY'
from pathlib import Path
import sys, gzip, hashlib, tempfile, re
src,out=map(Path,sys.argv[1:])
out.mkdir(parents=True,exist_ok=True)
sha={name:d for d,name in (r.split() for r in (src/'genome.sha256').read_text().splitlines())}
names=['TdZav_T2T_v2.fa','Zavitan_T2T_v2.chr.fa']
order=(src/'record_order.txt').read_text().splitlines()
if any((out/n).exists() for n in names): sys.exit('Output exists. Choose an empty destination.')
def unpack(key):
    with gzip.open(src/('TdZav_T2T_v2.'+key+'.fa.gz'),'rb') as f: return f.read()
unplaced={b.split(None,1)[0].decode():b'>'+b for b in unpack('unplaced').split(b'>') if b}
with tempfile.TemporaryDirectory(dir=out) as folder:
    d=Path(folder)
    with (d/names[0]).open('wb') as full,(d/names[1]).open('wb') as chrom:
        for key in order:
            if key in unplaced:
                full.write(unplaced.pop(key))
                continue
            with gzip.open(src/('TdZav_T2T_v2.'+key+'.fa.gz'),'rb') as f:
                head=f.readline()
                if head.split()[0]!=b'>'+key.encode():raise ValueError(key)
                full.write(head)
                chrom.write(b'>'+key.encode()+b'\n')
                # 3 x 80 bases become 4 x 60 bases. Carry the last incomplete row.
                carry=b''
                while True:
                    block=f.read(4*1024*1024)
                    if not block:break
                    full.write(block)
                    seq=carry+block.replace(b'\n',b'')
                    n=len(seq)//60*60
                    chrom.write(b''.join(seq[i:i+60]+b'\n' for i in range(0,n,60)))
                    carry=seq[n:]
                if carry:chrom.write(carry+b'\n')
    for n in names:
        h=hashlib.sha256()
        with (d/n).open('rb') as f:
            for part in iter(lambda:f.read(4*1024*1024),b''): h.update(part)
        if sha[n]!=h.hexdigest():sys.exit(n+' SHA-256 mismatch')
        print(n,h.hexdigest(),'OK')
    for n in names:(d/n).rename(out/n)
PY
