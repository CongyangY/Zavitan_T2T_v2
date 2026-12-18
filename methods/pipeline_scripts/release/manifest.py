"""Digest the distributable payload only, including both distributions of hard links."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib,os,csv,sys
gh=Path('github_release_assets')
def digest(p):
    m=hashlib.md5()
    h=hashlib.sha256()
    with p.open('rb') as f:
        for buf in iter(lambda:f.read(4194304),b''):
            m.update(buf);h.update(buf)
    return p.stat().st_size,h.hexdigest(),m.hexdigest()
def checks(folder,items):
    for name,i in [('SHA256SUMS.txt',1),('MD5SUMS.txt',2)]:
        (folder/name).write_text(''.join(f'{data[k][i]}  {k.relative_to(folder)}\n' for k in items))
items=sorted(p for p in Path('.').iterdir() if p.name.startswith(('TdZav_T2T_v2.','Zavitan_T2T_v2.')) and p.is_file() and not p.name.endswith('.tmp'))
items+=sorted(p for p in gh.iterdir() if p.is_file() and p.name not in ('SHA256SUMS.txt','MD5SUMS.txt'))
assert len([p for p in items if p.parent==gh and p.name.endswith('.fa.gz') and not '.HC.' in p.name])==15
if Path('benchmarks').exists():
    items+=sorted(p for p in Path('benchmarks').rglob('*') if p.is_file() and not p.name.startswith('.'))
for p in items:
    limit=2*1024**3 if p.parent==gh else int(4.5*1024**3)
    assert 0<p.stat().st_size<limit,p
assert sum(p.stat().st_size for p in items if p.parent!=gh)<50000000000
unique={p.stat().st_ino:p for p in items}
with ThreadPoolExecutor(4) as pool:res=dict(zip(unique,pool.map(digest,unique.values())))
data={p:res[p.stat().st_ino] for p in items}
checks(gh,[p for p in items if p.parent==gh])
checks(Path('.'),items)
with open('MANIFEST_CHECKSUMS.tsv','w') as out:
    print('target','path','bytes','sha256','md5',sep='\t',file=out)
    for p in items:print('GitHub' if p.parent==gh else ('Figure source' if len(p.parts)>1 else 'Zenodo+Figshare'),str(p),*data[p],sep='\t',file=out)
print(len(items),'verified size limits and checksums recorded')
