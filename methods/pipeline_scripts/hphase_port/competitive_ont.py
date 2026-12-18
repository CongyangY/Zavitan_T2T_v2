"""HPhase code_m85 verification on the v5 edit coordinates. PAF and BED are 0-based."""
import csv
import re
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path
from typing import NamedTuple
from statistics import median

from rye_stage_io import CHROMS, Fasta, read_table, write_table
from stage4_local_gapfill_v4 import edit_events, n_runs

# From code_m85/python/hphase/verify_patches.py, including the interior pairs.
def _windows(x, y, length):
    """Only complete 1 kb bins contribute; anchor bins are relative to the actual cut."""
    def around(cut):
        return [(a, a + 1000) for a in range(cut - 20_000, cut + 20_000, 1000)
                if 0 <= a and a + 1000 <= length]
    return around(x), around(y), [(a, a + 1000) for a in range(x, y - 999, 1000)]


def _decide(event, length, depths, chromosome_median):
    x, y = int(event["start0"]), int(event["end0"])
    left, right, interior = _windows(x, y, length)
    neighboring = [max(depths[a], depths[b]) for bins in (left, right, interior) for a, b in zip(bins, bins[1:])]
    outside_l = [depths[p] for p in left if p[1] <= x]
    outside_r = [depths[p] for p in right if p[0] >= y]
    ml, mr = (median(f) if f else None for f in (outside_l, outside_r))
    flank = median(outside_l + outside_r) if outside_l and outside_r else None
    high = sum(depths[p] > 3 * flank for p in interior) if flank is not None else 0
    collapse = high >= 3 and max(ml, mr) <= 1.5 * chromosome_median
    low = min(neighboring, default=None)
    tear = low is not None and low < .2 * chromosome_median
    reason = ",".join(key for key, hit in (("low_adjacent_depth", tear), ("collapsed_patch", collapse)) if hit)
    if chromosome_median <= 0:
        decision, reason = "unassessed", "zero_chromosome_median"
    elif low is None:
        decision, reason = "unassessed", "no_adjacent_full_windows"
    elif reason:
        decision = "revert"
    else:
        decision, reason = "retain", "depth_supported"
    return dict(decision=decision, reason=reason,
                chromosome_median=chromosome_median, lowest_adjacent_pair_max=low,
                left_flank_median=ml, right_flank_median=mr, local_flank_median=flank,
                internal_full_windows=len(interior), internal_high_windows=high)


def load_events(original, filled, gaps, terminals, audit):
    rows, ends = list(read_table(gaps)), list(read_table(terminals))
    edits = edit_events(original, rows, ends)
    medians, depths = {}, defaultdict(dict)
    for row in read_table(audit):
        key = row['seq'], int(row['patch'])
        p = int(row['bin_start']), int(row['bin_end'])
        d, med = float(row['hifi_depth']), int(row['median_depth'])
        if depths[key].setdefault(p, d) != d or medians.setdefault(key[0], med) != med:
            raise ValueError(f'Conflicting HiFi bins {key} {p}')
    events = {}
    for c, items in edits.items():
        info = ([r for r in ends if r['chromosome']==c and r['side']=='left'] +
                [r for r in rows if r['seq']==c and r['patch_bp']!=''] +
                [r for r in ends if r['chromosome']==c and r['side']=='right'])
        for i, (event, r) in enumerate(zip(items, info, strict=True)):
            x, y, kind = event[:3]
            key = c, i
            bins = _windows(x, y, filled.records[c][0])
            if set().union(*bins) != depths[key].keys():
                raise ValueError(f'HiFi audit does not match edit {key} {x}-{y}')
            e = dict(object_id=c, patch=i, kind=kind, start0=x, end0=y, patch_bp=y-x,
                     status=r.get('status',r.get('junction_status')), ont_reads=r['ont_reads'],
                     hifi_reads=r['hifi_reads'])
            e.update(_decide(e, filled.records[c][0], depths.pop(key), medians[c]))
            if e['decision']=='unassessed':
                raise ValueError(f'No usable HiFi evidence {key}')
            events[f'edit{len(events)}'] = e
    if depths or not events:
        raise ValueError('Unmatched HiFi audit')
    return edits, events


def prepare(gap, original):
    fa = Fasta(gap/'primary.gapfilled.fa')
    edits, events = load_events(Fasta(original), fa, gap/'gapfill_audit.tsv', gap/'terminal_bridge_audit.tsv',
                            gap/'patch_depth_audit.hifi_only.tsv')
    folder = gap/'m85'
    folder.mkdir(exist_ok=True)
    print(Counter(r['reason'] for r in events.values()))
    with (folder/'anchors').open('w') as f:
        for k,e in events.items():
            if e['reason']!='low_adjacent_depth':
                continue
            c=e['object_id']
            x,y,kind,seq,sign,a,b,left,ls,la,lb=edits[c][e['patch']]
            if kind=='gap':
                print(k,c,a-2000,a,'+',c,b,b+2000,'+',file=f)
            else:
                lo=la-2000 if ls=='+' else lb
                ro=b if sign=='+' else a-2000
                print(k,left,lo,lo+2000,ls,seq,ro,ro+2000,sign,file=f)
    with (folder/'events.tsv').open('w') as f, (folder/'edit_windows.fa').open('w') as out:
        w = csv.DictWriter(f, ['id', *next(iter(events.values()))], delimiter='\t', lineterminator='\n')
        w.writeheader()
        for name, e in events.items():
            w.writerow(dict(id=name, **e))
            if e['reason']=='low_adjacent_depth':
                c,x,y=e['object_id'], e['start0'], e['end0']
                a,b=max(0,x-20000), min(fa.records[c][0],y+20000)
                print('>'+name,fa.fetch(c,a,b),sep='\n',file=out)

# The original gap and terminal PAFs use different reference spaces. Recall on
# the edited windows, then require a single genomic alignment spanning both cuts.
_CIGAR = re.compile(r"(\d+)([M=XIDN])")


class Hit(NamedTuple):
    qs: int
    qe: int
    sign: str
    ts: int
    te: int
    cg: str
    mapq: int


def primary(paf):
    with open(paf) as stream:
        for line in stream:
            f = line.rstrip().split('\t')
            if any(t in ('tp:A:S', 'tp:A:I', 'tp:A:i') for t in f[12:]) or int(f[11])==255:
                continue
            cg = next(t[5:] for t in f[12:] if t.startswith('cg:Z:'))
            yield f[0], f[5], Hit(int(f[2]),int(f[3]),f[4],int(f[7]),int(f[8]),cg,int(f[11]))


def project_cut(hit, target):
    """Map a forward target boundary to the original read, including reverse-strand hits."""
    step = 1 if hit.sign == "+" else -1
    query = hit.qs if step == 1 else hit.qe
    if target == hit.ts:
        return query
    if target == hit.te:
        return hit.qe if step == 1 else hit.qs
    if not hit.ts < target < hit.te:
        return None
    ref, idx = hit.ts, 0
    for m in _CIGAR.finditer(hit.cg):
        if m.start() != idx:
            return None
        idx = m.end()
        length, op = int(m[1]), m[2]
        if op == "I":
            query += step * length
            continue
        if target <= ref + length:
            return query + (step * (target - ref) if op in "M=X" else 0)
        ref += length
        if op in "M=X":
            query += step * length
    return None


def recall(paf, events):
    votes = defaultdict(lambda: defaultdict(set))
    for q, key, h in primary(paf):
        e = events[key]
        x = min(int(e['start0']), 20000)
        y = x+int(e['patch_bp'])
        for side, a, b in ((0,x-2000,x), (1,y,y+2000)):
            if h.ts > a or h.te < b:
                continue
            qa, qb = project_cut(h, a), project_cut(h, b)
            if qa is None or qb is None or qa == qb:
                continue
            forward = h.sign == '+'
            lo, hi = sorted((qa, qb) if forward else (-qa, -qb))
            votes[key,q,forward][side].add((lo,hi))
    result = defaultdict(set)
    for (key,q,_),sides in votes.items():
        if any(l[1]<=r[0] for l in sides[0] for r in sides[1]):
            result[key].add(q)
    return result


def select(events, pafs, sources, dest, table):
    import pysam
    votes = defaultdict(set)
    for paf in pafs:
        for k,names in recall(paf, events).items():
            votes[k].update(names)
    write_table(table, ('id','qname'), ((k,n) for k in events for n in sorted(votes[k])))
    wanted = {q for k in votes if len(votes[k])>=2 for q in votes[k]}
    print('spanning names',len(wanted),'per edit',Counter(len(votes[k]) for k,e in events.items() if e['reason']=='low_adjacent_depth'),flush=True)
    with open(dest,'w') as out:
        for file in sources:
            with pysam.FastxFile(str(file)) as records:
                for r in records:
                    if r.name in wanted:
                        print('>'+r.name,r.sequence,sep='\n',file=out)
                        wanted.remove(r.name)
    if wanted:
        raise ValueError(f'Missing {len(wanted)} candidate reads')


def source_candidates(paf, anchors):
    """Lift retained source flanks through trims, including reverse terminal joins."""
    lookup = defaultdict(list)
    for line in open(anchors):
        key, c, a, b, s, d, x, y, t = line.split()
        lookup[c].append((key,0,int(a),int(b),s))
        lookup[d].append((key,1,int(x),int(y),t))
    votes = defaultdict(lambda: defaultdict(set))
    for q, node, h in primary(paf):
        for key, side, a, b, strand in lookup[node]:
            if h.ts > a or h.te < b:
                continue
            qa,qb = project_cut(h,a),project_cut(h,b)
            if qa is None or qb is None or qa==qb:
                continue
            forward = h.sign == strand
            votes[key,q,forward][side].add(tuple(sorted((qa,qb) if forward else (-qa,-qb))))
    return {(key,q) for (key,q,_),side in votes.items()
            if any(l[1]<=r[0] for l in side[0] for r in side[1])}


def depths(paf, events, names, genome):
    """code_m85 _depths. Union CIGAR match blocks per (edit, physical molecule)."""
    windows, allowed = {}, defaultdict(list)
    for k, qs in names.items():
        e=events[k]
        c=e['object_id']
        windows[k]=sorted(set().union(*_windows(e['start0'], e['end0'], genome.records[c][0])))
        if len(qs)>=2:
            for q in qs:
                allowed[q,c].append(k)
    spans, qualities = defaultdict(list), defaultdict(dict)
    for q,c,h in primary(paf):
        for k in allowed.get((q,c),()):
            x,y=events[k]['start0'],events[k]['end0']
            if h.ts>x-2000 or h.te<y+2000:
                continue
            qualities[k][q]=max(h.mapq,qualities[k].get(q,-1))
            if h.mapq<20:
                continue
            r=h.ts
            for count,op in _CIGAR.findall(h.cg):
                n=int(count)
                if op in 'M=X':
                    spans[k,q].append((r,r+n))
                if op!='I':
                    r+=n
            if r!=h.te:
                raise ValueError(f'Invalid genomic CIGAR: {k} {q}')
    support={k:dict.fromkeys(bins,0.) for k,bins in windows.items()}
    for (k,_),blocks in spans.items():
        bins,merged=windows[k],[]
        for a,b in sorted(blocks):
            if merged and a<=merged[-1][1]:
                merged[-1]=merged[-1][0],max(merged[-1][1],b)
            else:
                merged.append((a,b))
        for a,b in merged:
            i=bisect_right(bins,(a-1000,a))
            while i<len(bins) and bins[i][0]<b:
                lo,hi=bins[i]
                support[k][lo,hi]+=(min(hi,b)-max(lo,a))/1000
                i+=1
    return support,qualities


def decide_ont(events, genome, table, paf):
    names={k:set() for k,e in events.items() if e['reason']=='low_adjacent_depth'}
    for r in read_table(table):
        names[r['id']].add(r['qname'])
    evidence,qualities=depths(paf,events,names,genome)
    for k,support in evidence.items():
        e=events[k]
        if len(names[k])<2:
            e.update(ont_candidates=len(names[k]),ont_failure='insufficient_candidates')
            continue
        x,y=e['start0'],e['end0']
        left,right,inner=_windows(x,y,genome.records[e['object_id']][0])
        lhs=[support[b] for b in left if b[1]<=x]
        rhs=[support[b] for b in right if b[0]>=y]
        if not lhs or not rhs:
            raise ValueError('Missing flanking sequence '+k)
        flank=median(lhs+rhs)
        low=min((max(support[a],support[b]) for bins in (left,right,inner)
                 for a,b in zip(bins,bins[1:])),default=0.)
        peak=max((support[b] for b in inner),default=0.)
        mq=Counter(qualities[k].values())
        passing=sum(n for q,n in mq.items() if q>=20)
        failures=[]
        if passing<2: failures.append('few_competitive_spans')
        if min(median(lhs),median(rhs))<2: failures.append('low_ont_flank')
        if low<max(2.,.20*flank): failures.append('low_ont_pair')
        if peak>3*flank: failures.append('ont_peak')
        e.update(ont_candidates=len(names[k]),ont_spanning=len(qualities[k]),ont_mapq20=passing,
                 ont_mapq_histogram=','.join(f'{q}:{mq[q]}' for q in sorted(mq)),
                 ont_left_flank=median(lhs), ont_right_flank=median(rhs), ont_flank=flank,
                 ont_lowest_adjacent_pair_max=low,ont_internal_max=peak,ont_failure=','.join(failures))
        if not failures:
            e.update(decision='retain',reason='retain_ont_rescued')
    return {k:bins for k,bins in evidence.items() if len(names[k])>=2}


def source_table(paf, anchors, out):
    pairs=source_candidates(paf,anchors)
    write_table(out,('id','qname'),sorted(pairs))


def gather(folder):
    """One physical molecule can occur in several independent recall archives."""
    from concurrent.futures import ProcessPoolExecutor
    sources=defaultdict(set)
    for src in ('cache','ont_all_windows','ont'):
        for r in read_table(folder/(src+'.names')):
            sources[r['id'],r['qname']].add(src)
    events={r['id']:r for r in read_table(folder/'events.tsv')}
    files=[folder/'fresh'/(Path(line.split()[0]).stem+'.paf') for line in (folder/'input.log').read_text().splitlines()]
    if not files or not (folder/'all.ready').exists():
        raise ValueError('Incomplete ONT input')
    if not (folder/'missing.fa').stat().st_size:
        files=[]
    with ProcessPoolExecutor(8) as pool:
        for groups in pool.map(recall,files,[events]*len(files)):
            for k,names in groups.items():
                for q in names:
                    sources[k,q].add('fresh')
    counts=Counter(k for k,q in sources)
    write_table(folder/'spanning.tsv', ('id','qname','sources'),
                ((k,q,','.join(sorted(src))) for (k,q),src in sorted(sources.items())))
    wanted={q for k,q in sources if counts[k]>=2}
    (folder/'spanning.ids').write_text(''.join('>'+q+'\n' for q in sorted(wanted)))
    print(len(files),'parts,',len(wanted),'candidates,',Counter(counts.values()),flush=True)


def dedup(folder, stream):
    import pysam
    wanted={line.strip()[1:] for line in (folder/'spanning.ids').read_text().splitlines()}
    seqs={}
    with pysam.FastxFile(str(stream)) as f:
        for read in f:
            if read.name not in wanted or seqs.setdefault(read.name, read.sequence) != read.sequence:
                raise ValueError(f'Unexpected or inconsistent ONT record: {read.name}')
    if seqs.keys()!=wanted:
        raise ValueError(f'Missing {len(wanted-seqs.keys())} spanning molecules')
    with (folder/'spanning.fa.tmp').open('w') as f:
        for key in sorted(seqs):
            print('>'+key,seqs[key],sep='\n',file=f)
    (folder/'spanning.fa.tmp').replace(folder/'spanning.fa')


def verify(args, original, filled, bins):
    """Use the retained HiFi depth measurements, never the old rollback flags."""
    work = Path(args.ont_dir)
    edits, events = load_events(original,filled,args.audit,args.terminal_audit,bins)
    old = list(read_table(work/'events.tsv'))
    if len(old)!=len(events):
        raise ValueError('Incomplete recall plan')
    for (k,e),r in zip(events.items(),old,strict=True):
        if r['id']!=k or any(str(e[col])!=r[col] for col in ('object_id','patch','start0','end0','reason')):
            raise ValueError(f'Window mismatch at {k}')
        e['hifi_reason']=e['reason']
    if not (work/'competitive.paf').stat().st_size:
        raise ValueError('No genomic alignments in ONT competition')
    support = decide_ont(events,filled,work/'spanning.tsv',work/'competitive.paf')
    rejected = defaultdict(list)
    keyed = {}
    delta=Counter()
    for k,e in events.items():
        c,i=e['object_id'],e['patch']
        keyed[c,i]=k
        x,y,kind,seq,st,a,b,left,ls,la,lb=event=edits[c][i]
        e.update(verified_object=c,verified_start0=x+delta[c], verified_end0=y+delta[c])
        if e['decision']=='revert':
            rejected[c].append(event)
            e.update(verified_object='',verified_start0='',verified_end0='')
            if kind=='gap':
                delta[c]+=b-a-(y-x)
            elif kind=='left':
                delta[c]=b-a-y
    columns=list(dict.fromkeys(field for e in events.values() for field in e))
    dest = Path(args.depth_audit).with_name('verify_patches_hphase_audit.tsv')
    tmp = dest.with_suffix('.tsv.tmp')
    with tmp.open('w') as f:
        w=csv.DictWriter(f,['id',*columns],delimiter='\t',lineterminator='\n')
        w.writeheader()
        for k,e in events.items():
            w.writerow(dict(id=k,**e))
    out=Path(args.depth_audit)
    # Keep boundary_fail local to that cut or the interior. A failed event can
    # have a perfectly normal opposite flank, especially across long patches.
    rows=list(read_table(bins))
    grouped=defaultdict(list)
    for r in rows:
        key=keyed[r['seq'],int(r['patch'])]
        grouped[key,r['boundary']].append((int(r['bin_start']),float(r['hifi_depth'])))
    failed=set()
    for (key,label),points in grouped.items():
        e=events[key]
        if e['decision']!='revert':
            continue
        points.sort()
        if ((label=='interior' and 'collapsed_patch' in e['reason']) or
                any(b-a==1000 and max(u,v)<.2*e['chromosome_median']
                    for (a,u),(b,v) in zip(points,points[1:]))):
            failed.add((key,label))
    with out.with_suffix('.tsv.tmp').open('w') as f:
        cols=[*rows[0],'legacy_boundary_fail','ont_depth','decision','reason','ont_failure']
        w=csv.DictWriter(f,cols,delimiter='\t',lineterminator='\n')
        w.writeheader()
        for r in rows:
            k=keyed[r['seq'],int(r['patch'])]
            e=events[k]
            b=int(r['bin_start']),int(r['bin_end'])
            r.update(legacy_boundary_fail=r['boundary_fail'],boundary_fail=int((k,r['boundary']) in failed),
                     ont_depth=support[k][b] if k in support else '',
                     decision=e['decision'],reason=e['reason'],ont_failure=e.get('ont_failure',''))
            w.writerow(r)
    tmp.replace(dest)
    out.with_suffix('.tsv.tmp').replace(out)
    print('m85:',Counter(e['reason'] for e in events.values()),flush=True)
    return rejected


def cache(gap):
    import pysam
    reads={}
    for directory in (gap,gap.parent/'04_gapclose_v4_test',gap.parent/'04_gapclose_v5'):
        for file in sorted((directory/'_scratch').glob('ONT*.fq')):
            with pysam.FastxFile(str(file)) as records:
                for r in records:
                    if reads.setdefault(r.name,r.sequence)!=r.sequence:
                        raise ValueError('Conflicting cached molecules: '+r.name)
    with (gap/'m85/cached.fa').open('w') as out:
        for n,s in reads.items():
            print('>'+n,s,sep='\n',file=out)


def initial_candidates():
    import pysam
    events={r['id']:r for r in read_table('events.tsv')}
    select(events,['cache.paf'],['cached.fa'],'cache.span.fa','cache.names')
    counts=Counter(r['id'] for r in read_table('cache.names'))
    with open('missing.fa','w') as out, pysam.FastxFile('edit_windows.fa') as records:
        for r in records:
            if counts[r.name]<2:
                print('>'+r.name,r.sequence,sep='\n',file=out)


def measure_hifi(gap, original):
    """Create the HiFi bin table with mosdepth only if round one has no archive."""
    import gzip
    import subprocess
    from tempfile import TemporaryDirectory
    fa = Fasta(gap/'primary.gapfilled.fa')
    edits = edit_events(Fasta(original), list(read_table(gap/'gapfill_audit.tsv')),
                        list(read_table(gap/'terminal_bridge_audit.tsv')))
    regions = []
    for c, items in edits.items():
        for i, (x,y,kind,*_) in enumerate(items):
            left,right,interior = _windows(x,y,fa.records[c][0])
            for tag, group in {x:left, y:right, 'interior':interior}.items():
                regions.extend((c,a,b,f'{kind}:{i}:{tag}') for a,b in group)
    with TemporaryDirectory(dir=gap/'m85') as folder:
        bed, prefix = Path(folder)/'bins.bed', Path(folder)/'hifi'
        with bed.open('w') as f:
            for row in sorted(regions):
                print(*row,sep='\t',file=f)
        subprocess.run(['mosdepth','-n','-F','3844','-t','16','--by',bed,prefix,
                        gap/'hifi.gapfilled.bam'],check=True)
        med = defaultdict(int)
        with open(str(prefix)+'.mosdepth.global.dist.txt') as f:
            for line in f:
                c,d,fraction = line.split()
                if float(fraction)>=0.5:
                    med[c] = max(med[c],int(d))
        rows=[]
        with gzip.open(str(prefix)+'.regions.bed.gz','rt') as f:
            for line in f:
                c,a,b,label,d = line.split()
                rows.append((c,*label.split(':'),a,b,d,med[c],''))
        dest=gap/'patch_depth_audit.hifi_only.tsv'
        tmp=Path(folder)/'bins.tsv'
        write_table(tmp,'seq kind patch boundary bin_start bin_end hifi_depth median_depth boundary_fail'.split(),rows)
        tmp.replace(dest)


def check_assembly(gap, target, original):
    """Count actual N runs and test sequence restoration at each internal cut."""
    fa, before, source = Fasta(target), Fasta(gap/'primary.gapfilled.fa'), Fasta(original)
    gaps = list(read_table(gap/'gapfill_audit.tsv'))
    events = edit_events(source,gaps,list(read_table(gap/'terminal_bridge_audit.tsv')))
    pending = Counter(r['seq'] for r in gaps if not r['patch_bp'])
    audit = list(read_table(gap/'verify_patches_hphase_audit.tsv'))
    rows = []
    for c in CHROMS:
        records = [r for r in audit if r['object_id']==c]
        delta = reverted = 0
        for r,event in zip(records,events[c],strict=True):
            x,y,kind,seq,st,a,b,left,ls,la,lb=event
            if r['decision']=='retain':
                if int(r['verified_start0'])!=x+delta or int(r['verified_end0'])!=y+delta or (
                        fa.fetch(c,x+delta,y+delta)!=before.fetch(c,x,y)):
                    raise ValueError('Incorrect retained patch '+r['id'])
            elif kind=='gap':
                if fa.fetch(c,x+delta,x+delta+b-a)!=source.fetch(c,a,b):
                    raise ValueError('Original gap and trims not restored '+r['id'])
                delta += b-a-(y-x)
                reverted += 1
            else:
                if fa.fetch(seq)!=source.fetch(seq):
                    raise ValueError('Detached terminal donor mismatch '+seq)
                if kind=='left':
                    delta=b-a-y
                elif fa.fetch(c,x+delta)!=source.fetch(left,la,lb):
                    raise ValueError('Terminal trim mismatch '+c)
        size=fa.records[c][0]
        runs=[(a,b) for a,b in n_runs(fa,c) if a>0 and b<size]
        if len(runs)!=pending[c]+reverted:
            raise ValueError(f'{c} unexpected internal gaps: {len(runs)} vs {pending[c]}+{reverted}')
        l,r=fa.fetch(c,0,50000),fa.fetch(c,size-50000,size)
        lt=max((len(m[0])//7 for m in re.finditer('(?:CCCTAAA)+',l) if m.start()<=5000),default=0)
        rt=max((len(m[0])//7 for m in re.finditer('(?:TTTAGGG)+',r) if len(r)-m.end()<=5000),default=0)
        counts=Counter(e['reason'] for e in records)
        rows.append((c,size,pending[c],counts['depth_supported'],counts['retain_ont_rescued'],
                     reverted,sum(e['kind']!='gap' and e['decision']=='revert' for e in records),
                     len(runs),sum(b-a for a,b in runs),lt,rt,int(min(lt,rt)>=10)))
    fields='chromosome length_bp gapfilled_gaps hifi_supported ont_rescued reverted_gaps detached_terminals verified_gaps gap_bp left_CCCTAAA_units right_TTTAGGG_units dual_telo'
    write_table(gap/'verified_chromosomes.tsv.tmp',fields.split(),rows)
    (gap/'verified_chromosomes.tsv.tmp').replace(gap/'verified_chromosomes.tsv')
    print('verified',len(audit),'edits,',sum(r[7] for r in rows),'internal gaps',flush=True)


def check_bam(target, bam):
    """Exercise the CSI across all references before publishing the BAM."""
    import pysam
    fa=Fasta(target)
    with pysam.AlignmentFile(str(bam),'rb',require_index=True) as b:
        if list(zip(b.references,b.lengths))!=list(fa.lengths().items()):
            raise ValueError('BAM @SQ differs from FASTA index')
        if b.header.get('HD',{}).get('SO')!='coordinate':
            raise ValueError('BAM header lacks coordinate sort order')
        for name in b.references:
            record=next(b.fetch(name),None)
            if name in CHROMS and record is None:
                raise ValueError('No indexed alignments for '+name)
            if record and record.reference_name!=name:
                raise ValueError('Wrong reference returned for '+name)
        print('BAM @SQ + CSI fetch OK:',len(b.references),'sequences',flush=True)
