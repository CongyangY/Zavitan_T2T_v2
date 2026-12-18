"""Offline plan by default. API references in PUBLISHING.md. No automatic publication."""
import argparse,csv,hashlib,json,os
from pathlib import Path
from urllib.parse import urlparse,quote

def options(service):
    p=argparse.ArgumentParser(description='Plan an archive deposit or explicitly upload to a draft')
    p.add_argument('--root',type=Path,help='Directory of verified release assets')
    p.add_argument('--manifest',type=Path,default=Path(__file__).resolve().parents[1]/'MANIFEST_CHECKSUMS.tsv')
    p.add_argument('--metadata',type=Path,help='Platform-specific metadata JSON object, without tokens')
    p.add_argument('--draft','--private',action='store_true',default=True)
    p.add_argument('--execute',action='store_true',help='Actually contact the service and write a draft')
    p.add_argument('--resume',type=int,help='Existing private draft ID')
    p.add_argument('--reserve-doi',action='store_true')
    args=p.parse_args()
    with args.manifest.open() as f:
        records=[d for d in csv.DictReader(f,delimiter='\t') if service in d['target'].split('+')]
    if not records:raise SystemExit('No deliverable files in manifest')
    if args.execute and (not args.root or (not args.metadata and not args.resume)):
        p.error('Execution requires --root plus --metadata or --resume')
    if args.root:
        for d in records:
            path=args.root/d['path']
            if path.name!=d['path'] or path.stat().st_size!=int(d['bytes']):raise SystemExit('Invalid asset '+str(path))
            sha=hashlib.sha256()
            with path.open('rb') as f:
                for block in iter(lambda:f.read(4194304),b''):sha.update(block)
            if sha.hexdigest()!=d['sha256']:raise SystemExit('Invalid digest '+str(path))
    print(service,'draft,',len(records),'files,',sum(int(d['bytes']) for d in records),'bytes')
    if not args.execute:
        print('Offline plan only. No credentials read and no network calls.')
        return
    token=os.environ.get('ZENODO_ACCESS_TOKEN' if service=='Zenodo' else 'FIGSHARE_TOKEN')
    if not token:raise SystemExit('Missing access token in environment')
    meta=json.loads(args.metadata.read_text()) if args.metadata else {}
    if not args.resume and not meta.get('title'):raise SystemExit('Metadata must contain a title')
    import requests
    base='https://zenodo.org/api' if service=='Zenodo' else 'https://api.figshare.com/v2'
    def request(method,uri,**kw):
        url=base+uri if uri.startswith('/') else uri
        if not url.startswith(base+'/'): raise SystemExit('Unexpected API URL')
        auth=('Bearer ' if service=='Zenodo' else 'token ')+token
        response=requests.request(method,url,headers={'Authorization':auth},timeout=(20,600),allow_redirects=False,**kw)
        if not 200<=response.status_code<300:raise SystemExit(f'{service} {method} request failed with HTTP {response.status_code}')
        return response.json() if response.content else {}
    if service=='Zenodo':
        root='/deposit/depositions'
        if args.resume:
            rec=request('GET',root+'/'+str(args.resume))
        else:
            if args.reserve_doi:meta['prereserve_doi']=True
            rec=request('POST',root,json={'metadata':meta})
        if rec.get('submitted') is not False:raise SystemExit('Only draft deposits can receive files')
        print('Zenodo draft',rec['id'],rec.get('metadata',{}).get('prereserve_doi',''),flush=True)
        existing={f['filename']:f['checksum'].split(':')[-1] for f in rec.get('files',[])}
        for d in records:
            name=d['path']
            if name in existing:
                if existing[name]!=d['md5']:raise SystemExit('Existing file differs '+name)
                continue
            with (args.root/name).open('rb') as f:
                reply=request('PUT',rec['links']['bucket']+'/'+quote(name,safe=''),data=f)
            if reply['checksum'].split(':')[-1]!=d['md5']:raise SystemExit('Checksum mismatch '+name)
            print('Verified',name,flush=True)
    else:
        root='/account/articles'
        if args.resume:loc=root+'/'+str(args.resume)
        else:loc=request('POST',root,json=meta)['location']
        rec=request('GET',loc)
        if rec.get('is_public') is not False:raise SystemExit('Article must be private')
        print('Figshare private article',rec['id'],flush=True)
        if args.reserve_doi and not rec.get('doi'):
            print('DOI reservation',request('POST',loc+'/reserve_doi').get('doi','requested'))
        files=loc+'/files'
        existing={f['name']:f for f in request('GET',files)}
        for d in records:
            name=d['path']
            if name in existing:
                if existing[name].get('computed_md5')!=d['md5']:raise SystemExit('Conflicting or incomplete file '+name)
                continue
            floc=request('POST',files,json=dict(name=name,size=int(d['bytes']),md5=d['md5']))['location']
            u=request('GET',floc)['upload_url']
            purl=urlparse(u)
            if purl.scheme!='https' or not (purl.hostname or '').endswith('.figshare.com'):
                raise SystemExit('Unexpected upload destination')
            # File parts go to the dedicated upload host without an API credential.
            def part(method,path,**kw):
                res=requests.request(method,u+path,allow_redirects=False,timeout=(20,600),**kw)
                if not 200<=res.status_code<300:raise SystemExit(f'Part transfer failed with HTTP {res.status_code}')
                return res
            desc=part('GET','').json()
            with (args.root/name).open('rb') as f:
                for item in desc['parts']:
                    start,end=int(item['startOffset']),int(item['endOffset'])
                    f.seek(start)
                    part('PUT','/'+str(item['partNo']),data=f.read(end-start+1))
            request('POST',floc)
            result=request('GET',floc)
            if result.get('computed_md5')!=d['md5']:raise SystemExit('Server checksum pending or mismatched for '+name)
            print('Verified',name,flush=True)
