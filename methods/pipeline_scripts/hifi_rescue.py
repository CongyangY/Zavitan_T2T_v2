"""Rescue only complete FASTQ ranges strictly before the disk-sort boundary."""
from pathlib import Path

parts = sorted(Path('.').glob('part.*.names'))
assert len(parts) == 3 and all(f.with_suffix('.ok').exists() for f in parts)
K = sum(int(f.with_suffix('.stat').read_text().split()[1]) for f in parts)
index = {}
ends,stats=[],[]
for i in range(45):
    st = list(map(int,Path(f'{i:03}.stats').read_text().split()))
    stats.append(st)
    with open(f'{i:03}.ids','rb') as f:
        for line in f:
            index[line.rstrip()] = len(index)
    ends.append(len(index))
    assert ends[-1]==sum(s[2] for s in stats), "non-unique input IDs"
seen=bytearray(len(index))
for f in parts:
    with open(f,'rb') as src:
        for line in src:
            name,flag=line.split()
            if not int(flag)&2304:
                seen[index[name]]+=1
    print(f,seen.count(1),seen.find(0),seen.rfind(1),flush=True)
assert seen.count(1)==K
print('range\tend\tprimary_missing',flush=True)
start=0
for i,end in enumerate(ends):
    print(i,end,seen.count(0,start,end),sep='\t')
    start=end
# Require the entire following range as a guard against concurrent Winnowmap
# minibatches reaching sort in a different order. Exclude ALL other records.
stop=next(i for i,end in enumerate(ends) if end>seen.find(0))-1
assert stop>0
n=ends[stop-1]
assert seen.count(1,0,n)==n
with open('input.ids','wb') as dest:
    for j in range(stop):
        dest.write(Path(f'{j:03}.ids').read_bytes())
with open('emitted.tsv','wb') as kept:
    for f in parts:
        skipped=set()
        with open(f,'rb') as src:
            for line in src:
                name=line.split()[0]
                if index[name]>=n:
                    skipped.add(name)
                else:
                    kept.write(line)
        f.with_suffix('.exclude').write_bytes(b''.join(s+b'\n' for s in skipped))
before,blocked,kept,bp=map(sum,zip(*stats[:stop]))
assert n==kept==before-blocked
Path('counts').write_text(f'{before}\t{blocked}\t{n}\t{bp}\n')
Path('order').write_text(''.join(f'{k:03}\n' for k in range(stop)))
Path('redo').write_text(''.join(f'{k:03}\n' for k in range(stop,45)))
print('disk_primary\tsafe_primary\tsafe_bp\tboundary_primary_remap\tfirst_range_remapped')
print(K,n,bp,K-n,f'{stop:03}',sep='\t')
