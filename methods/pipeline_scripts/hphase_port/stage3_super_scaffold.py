#!/usr/bin/env python3
"""Complete split chromosome arms/subtelomeres and separate alt-haplotigs & cobionts.

Operates non-destructively on YaHS scaffolds + WN v1.0 oriented chromosomes using four
orthogonal evidence layers:
  1. Multi-alignment CDS allelic duplication check (primary + secondary alignments)
  2. Core-chromosome k=31 k-mer existence + single-copy SUNk fraction
  3. SUNk-anchored Hi-C terminal contact specificity and L/R half polarization
  4. Terminal telomere polarity ((CCCTAAA)n at 5' left, (TTTAGGG)n at 3' right) & exact GFA overlaps
"""
from bisect import bisect_right
from tempfile import TemporaryDirectory
from statistics import median
import argparse
import re
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

from rye_stage_io import Bed, CHROMS, Fasta, reverse_complement, read_table, read_paf, write_fasta, write_table
from stage3_sunk_graph_scaffold import agp_rows, rho, transcripts

SATELLITE_FAMILIES = {"pSc119.2", "pSc200", "pSc250", "TaiI", "45S_rDNA", "5S_rDNA", "CentT566", "GAA_sat", "pAs1"}
RETROELEMENT_FAMILIES = {"Cereba", "Bilby", "Quinta"}


def flip(strand):
    return {"+": "-", "-": "+"}[strand]


def row_span(row):
    return int(row[5]) if row[4] in {"N", "U"} else int(row[7]) - int(row[6]) + 1


def reverse_agp_rows(rows):
    out = []
    for row in reversed(rows):
        r = row.copy()
        if r[4] not in {"N", "U"}:
            r[8] = flip(r[8])
        out.append(r)
    return out


def terminal_telomere_units(fasta, seq_name, span=5000, min_units=10):
    ln = fasta.records[seq_name][0]
    lseq = fasta.fetch(seq_name, 0, min(span, ln)).upper()
    rseq = fasta.fetch(seq_name, max(0, ln - span), ln).upper()
    l_units = max((len(m[0]) // 7 for m in re.finditer(r"(?:CCCTAAA)+", lseq) if m.start() <= 4500), default=0)
    r_units = max((len(m[0]) // 7 for m in re.finditer(r"(?:TTTAGGG)+", rseq) if len(rseq) - m.end() <= 4500), default=0)
    return (l_units if l_units >= min_units else 0), (r_units if r_units >= min_units else 0)


def parse_gfa_depths_and_links(gfa_path):
    rd = {}
    overlaps = {}  # (a, sa, b, sb) -> overlap_bp
    with open(gfa_path) as handle:
        for line in handle:
            if line.startswith("S\t"):
                parts = line.rstrip().split("\t")
                val = next((int(x[5:]) for x in parts[3:] if x.startswith("rd:i:")), -1)
                rd[parts[1]] = val
            elif line.startswith("L\t"):
                parts = line.rstrip().split("\t")
                a, sa, b, sb, cigar = parts[1], parts[2], parts[3], parts[4], parts[5]
                m = re.fullmatch(r"(\d+)M", cigar)
                if m and a != b:
                    ov = int(m[1])
                    overlaps[a, sa, b, sb] = ov
                    overlaps[b, flip(sb), a, flip(sa)] = ov
    return rd, overlaps


def parse_kmer_existence(path):
    frac = {}
    if not path or not Path(path).is_file():
        return frac
    with open(path) as handle:
        for line in handle:
            cols = line.split()
            if len(cols) >= 4:
                n_seq, in_db = int(cols[1]), int(cols[3])
                frac[cols[0]] = (in_db / n_seq) if n_seq else 0.0
    return frac



class ContactEvidence:
    """Four raw-scaffold corners and equal-width genomic windows around internal gaps."""

    flank = 20_000_000

    def __init__(self, lengths, internal_candidates, candidates, gaps, end_window):
        self.lengths = lengths
        self.internal_candidates = internal_candidates
        self.candidates = candidates
        self.gaps = gaps
        self.end_window = end_window
        self.corners = defaultdict(Counter)
        self.mate_positions = defaultdict(lambda: defaultdict(Counter))
        self.gap_counts = defaultdict(Counter)

    def end(self, name, x):
        length = self.lengths[name]
        window = min(self.end_window, length / 2)
        return 'L' if x < window else 'R' if x >= length-window else None

    def add(self, a, x, b, y, n):
        if a == b or (a not in self.candidates and b not in self.candidates):
            return
        ea, eb = self.end(a, x), self.end(b, y)
        if ea and eb:
            self.corners[a,b][ea+eb] += n
            self.corners[b,a][eb+ea] += n
        for sc, p, target, q in ((a,x,b,y),(b,y,a,x)):
            if sc not in self.internal_candidates:
                continue
            self.mate_positions[sc][target][q] += n
            gaps = self.gaps.get(target, ())
            half = 'L' if p < self.lengths[sc]/2 else 'R'
            for mid in gaps[bisect_right(gaps,q-self.flank):bisect_right(gaps,q+self.flank)]:
                self.gap_counts[sc,target,mid][('L' if q < mid else 'R')+half] += n

    def insertion_support(self, sc, target, mid, strand, calibrated=False):
        counts = self.gap_counts[sc,target,mid]
        wanted = ('LL','RR') if strand=='+' else ('LR','RL')
        ok = all(counts[k] > counts[k[0]+('R' if k[1]=='L' else 'L')] for k in wanted)
        signal = sum(counts.values())
        # Slide a full 40-Mb window at observed coordinates; a fixed grid can
        # split a competing locus across bins and inflate enrichment.
        cis = trans = 0
        for name, weights in self.mate_positions[sc].items():
            coords = sorted(weights)
            left = running = 0
            for right, pos in enumerate(coords):
                if name == target and mid-self.flank <= pos < mid+self.flank:
                    left, running = right+1, 0
                    continue
                while left < right and (pos-coords[left] >= 2*self.flank or
                        name == target and coords[left] < mid-self.flank and pos >= mid+self.flank):
                    running -= weights[coords[left]]
                    left += 1
                running += weights[pos]
                if name==target:cis=max(cis,running)
                else:trans=max(trans,running)
        best_gap = max((sum(v.values()) for (candidate, _, _), v in self.gap_counts.items()
                        if candidate == sc), default=0)
        self.last_trans=trans
        background=cis if calibrated else max(cis,trans)
        ok=ok and (not calibrated or signal>=1.4*trans)
        return ok and signal >= best_gap and signal >= 2.5*max(1,background), counts, signal, background


def oriented_corners(evidence, left, right):
    counts = evidence.corners[left[0],right[0]]
    ends = lambda s: 'LR' if s=='+' else 'RL'
    return [counts[a+b] for a in ends(left[1]) for b in ends(right[1])]


def bracket_gap(anchor_genes, left_bounds, right_bounds, candidate_positions, core_strand):
    """Compare the candidate's central gene interval with the two proximal block ends."""
    l0,l1 = left_bounds
    r0,r1 = right_bounds
    left = sorted((bp,ref) for bp,ref in anchor_genes if l0<=bp<l1)[-5:]
    right = sorted((bp,ref) for bp,ref in anchor_genes if r0<=bp<r1)[:5]
    if not left or not right or not candidate_positions:
        return False
    a,b = median(x[1] for x in left),median(x[1] for x in right)
    q = sorted(candidate_positions)
    return (a<b if core_strand=="+" else b<a) and min(a,b)<q[len(q)//4]<=q[3*len(q)//4]<max(a,b)


def query_hic_contacts(samtools, bam_path, cand_contigs, contig_to_scaf, scaf_len, core_scaf_to_chr, end_window, evidence=None):
    total_to_chr = defaultdict(Counter)
    end_hits = defaultdict(Counter)
    half_hits = defaultdict(Counter)
    if not cand_contigs or not bam_path:
        return total_to_chr, end_hits, half_hits
    cmd = [samtools, "view", "-@", "8", "-F", "3852", str(bam_path), *sorted(set(cand_contigs))]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
    for line in proc.stdout:
        f = line.split("\t", 9)
        c1, pos1, rnext, pos2 = f[2], int(f[3]), f[6], int(f[7])
        if rnext in {"=", "*"}:
            continue
        sc1 = contig_to_scaf.get(c1)
        sc2 = contig_to_scaf.get(rnext)
        if not sc1 or not sc2 or sc1[0] == sc2[0]:
            continue
        s1_name, s1_lo, s1_hi, s1_str = sc1[:4]
        y1 = (s1_lo - 1 + pos1) if s1_str == "+" else (s1_hi - pos1)
        h_side = "L" if y1 * 2 <= scaf_len[s1_name] else "R"

        if evidence is not None:
            # Indexed view emits both mates when both source contigs were queried.
            if sc2[0] not in evidence.candidates or not int(f[1]) & 128:
                def local(entry, pos):
                    _, lo, hi, strand, start = entry
                    return lo-1 + pos-start if strand=='+' else hi-1 - (pos-start)
                evidence.add(s1_name,local(sc1,pos1),sc2[0],local(sc2,pos2),1)
        if sc2[0] in core_scaf_to_chr:
            m_chr, m_ori = core_scaf_to_chr[sc2[0]]
            _, s2_lo, s2_hi, s2_str = sc2[:4]
            y2 = (s2_lo - 1 + pos2) if s2_str == "+" else (s2_hi - pos2)
            clen = scaf_len[sc2[0]]
            cpos = y2 if m_ori == "+" else (clen - y2)
            total_to_chr[s1_name][m_chr] += 1
            if cpos <= end_window:
                ek = (m_chr, "left")
                end_hits[s1_name][ek] += 1
                half_hits[s1_name, ek][h_side] += 1
            elif cpos >= clen - end_window:
                ek = (m_chr, "right")
                end_hits[s1_name][ek] += 1
                half_hits[s1_name, ek][h_side] += 1
    rc = proc.wait()
    if rc != 0:
        raise RuntimeError(f"samtools view exited with status {rc}")
    return total_to_chr, end_hits, half_hits


def juicebox_contacts(args, yahs_agp, candidates, core, lengths, evidence=None):
    """Project unnormalized upper-triangle cells from the original YaHS pre -a layout."""
    assembly = Path(args.juicebox_assembly)
    lift = agp_rows(assembly.with_suffix(".liftover.agp"))
    fragments, groups = {}, []
    with assembly.open() as handle:
        for line in handle:
            if line.startswith(">"):
                label, number, size = line[1:].split()
                fragments[int(number)] = label, int(size)
            elif line.strip():
                groups.append(list(map(int, line.split())))
    if len(groups) != len(yahs_agp):
        raise ValueError("Juicebox and YaHS scaffold counts differ")
    ends, intervals, used = [], [], set()
    global_bp = 0
    for ids, (name, rows) in zip(groups, yahs_agp.items()):
        parts = [r for r in rows if r[4] == "W"]
        if len(parts) != len(ids):
            raise ValueError(f"Juicebox component count differs for {name}")
        for number, row in zip(ids, parts):
            label, size = fragments[abs(number)]
            source, = lift[label]
            if (abs(number) in used or source[4:8] != row[4:8] or source[8] != "+"
                    or row[8] != ("+" if number > 0 else "-") or size != row_span(row)):
                raise ValueError(f"Juicebox liftover/strand disagrees with YaHS: {label} / {name}")
            used.add(abs(number))
            intervals.append((name, global_bp, int(row[1]) - 1))
            global_bp += size
            ends.append(global_bp)
    if used != fragments.keys():
        raise ValueError("Unused Juicebox fragments")
    # YaHS linear_scale() divides gapless global positions before Juicer binning.
    scale = 1 + global_bp // 2_100_000_000
    resolution = args.hic_bin_size
    if resolution <= 0:
        raise ValueError("Hi-C bin size must be positive")
    bins, measurable = {}, set()
    physical = {}
    width = scale * resolution
    for start in range(0, global_bp, width):
        stop = min(start + width, global_bp)
        mid = (start + stop) // 2
        name, origin, local = intervals[bisect_right(ends, mid)]
        # Cells across scaffold junctions can contain contacts from two objects.
        if intervals[bisect_right(ends, start)][0] != intervals[bisect_right(ends, stop-1)][0]:
            continue
        pos = local + mid - origin
        physical[start // scale] = (name,pos)
        if name in candidates:
            bins[start // scale] = (name, "L" if pos * 2 <= lengths[name] else "R")
            measurable.add(name)
        elif name in core:
            chrom, strand = core[name]
            cpos = pos if strand == "+" else lengths[name] - pos
            side = "left" if cpos <= args.end_window else "right" if cpos >= lengths[name] - args.end_window else None
            bins[start // scale] = (chrom, side)
    total, end, half = defaultdict(Counter), defaultdict(Counter), defaultdict(Counter)
    def count(path):
        count_rows = 0
        with open(path) as handle:
            for line in handle:
                x, y, value = line.split()
                a, b = bins.get(int(x)), bins.get(int(y))
                count_rows += 1
                if evidence is not None and int(x) in physical and int(y) in physical:
                    weight = float(value)
                    if weight < 0 or not weight.is_integer():
                        raise ValueError(f"Invalid contact count {value}")
                    evidence.add(*physical[int(x)], *physical[int(y)], int(weight))
                if not a or not b:
                    continue
                if b[0] in candidates:
                    a, b = b, a
                if a[0] not in candidates or b[0] not in CHROMS:
                    continue
                weight = float(value)
                if weight < 0 or not weight.is_integer():
                    raise ValueError(f"Expected an observed NONE count, got {value}")
                n = int(weight)
                total[a[0]][b[0]] += n
                if b[1]:
                    end[a[0]][b] += n
                    half[a[0], b][a[1]] += n
        if not count_rows:
            raise ValueError("Empty Juicebox observed contact dump")
    if args.hic_contacts_tsv:
        count(args.hic_contacts_tsv)
    else:
        with TemporaryDirectory(dir=Path(args.out_prefix).parent) as tmp:
            dump = Path(tmp) / "contacts.tsv"
            subprocess.run([args.java, "-Djava.awt.headless=true", "-Xmx16G", "-jar", args.juicer_jar,
                            "dump", "observed", "NONE", args.juicebox_hic, "assembly", "assembly",
                            "BP", str(resolution), str(dump)], check=True)
            count(dump)
    return total, end, half, measurable


def choose_orientation(side, l_telo, r_telo, gene_rho, lr_counts):
    # 1. Canonical terminal telomere polarity takes top priority:
    #    left (5') end requires CCCTAAA at outer left -> '+' if l_telo>0, '-' if r_telo>0
    #    right (3') end requires TTTAGGG at outer right -> '+' if r_telo>0, '-' if l_telo>0
    if l_telo > 0 and r_telo == 0:
        return ("+" if side == "left" else "-"), "telomere_polarity"
    if r_telo > 0 and l_telo == 0:
        return ("-" if side == "left" else "+"), "telomere_polarity"
    # 2. High-confidence gene collinearity gradient:
    if gene_rho is not None and abs(gene_rho) >= 0.70:
        return ("+" if gene_rho > 0 else "-"), "cds_collinearity"
    # 3. Hi-C L/R half contact asymmetry toward the target chromosome junction:
    #    For 'left' prepend, the inner (right) end of the oriented scaffold touches the chromosome:
    #      if L_half > R_half, flip '-' so L_half moves to the right (inner) junction.
    #    For 'right' append, the inner (left) end of the oriented scaffold touches the chromosome:
    #      if R_half > L_half, flip '-' so R_half moves to the left (inner) junction.
    l_cnt, r_cnt = lr_counts["L"], lr_counts["R"]
    if side == "left":
        return ("-" if l_cnt > r_cnt else "+"), "hic_half_asymmetry"
    return ("-" if r_cnt > l_cnt else "+"), "hic_half_asymmetry"


def write_agp_and_fasta(contigs_fa, obj_rows_map, out_fa_path, out_agp_path):
    with open(out_fa_path, "w") as out_fa, open(out_agp_path, "w") as out_agp:
        for obj, rows in obj_rows_map.items():
            pos = 0

            def seq_gen():
                nonlocal pos
                for part, row in enumerate(rows, 1):
                    ln = row_span(row)
                    print(obj, pos + 1, pos + ln, part, *row[4:], sep="\t", file=out_agp)
                    pos += ln
                    if row[4] in {"N", "U"}:
                        yield "N" * ln
                    else:
                        yield from contigs_fa.chunks(row[5], int(row[6]) - 1, int(row[7]), row[8])

            write_fasta(out_fa, obj, seq_gen())



def load_lo7(paf, markers, raw, source=None):
    meta = {r['marker_id']:(r['chromosome'],float(r['cm'])) for r in read_table(markers)}
    per = defaultdict(list)
    by_component = defaultdict(list)
    source=raw if source is None else source
    placement={r[5]:(s,r) for s,rows in raw.items() for r in rows if r[4]=='W'}
    stops = {s:[int(r[2]) for r in rows] for s,rows in source.items()}
    for h in read_paf(paf):
        if h.query not in meta or h.qend-h.qstart < .8*h.qlen or h.identity < .85:
            continue
        if h.target not in source:
            raise ValueError(f"Lo7 PAF must use raw YaHS coordinates: {h.target}")
        pos = (h.start+h.end)//2
        r = source[h.target][bisect_right(stops[h.target],pos)]
        if r[4]!='W':
            continue
        c,cm = meta[h.query]
        rel = pos-int(r[1])+1
        x=int(r[6])-1+rel if r[8]=='+' else int(r[7])-1-rel
        target,t=placement[r[5]]
        per[target].append((c,cm,int(t[1])-1+(x-int(t[6])+1 if t[8]=='+' else int(t[7])-1-x)))
        by_component[r[5]].append((c,cm,x))
    return per,by_component


def marey(points):
    groups = defaultdict(list)
    for cm,bp in points:
        groups[cm].append(bp)
    order = sorted((cm,median(vals)) for cm,vals in groups.items())
    return rho(*zip(*order)) if len(order)>1 else None


def core_marey(rows, chrom, by_component):
    pos=0
    pts=[]
    for r in rows:
        if r[4]=='W':
            lo,hi=int(r[6])-1,int(r[7])
            pts.extend((cm,pos+(x-lo if r[8]=='+' else hi-1-x)) for c,cm,x in by_component[r[5]]
                       if c==chrom and lo<=x<hi)
        pos+=row_span(r)
    return marey(pts)


class BoundaryMatrix:
    """Read native Juicebox bins at the two ends of a proposed AGP junction."""
    def __init__(self,args,raw):
        self.args=args
        self.source={}
        pos=0
        for rows in raw.values():
            for r in rows:
                if r[4]=='W':
                    self.source[r[5]]=(pos,r)
                    pos+=row_span(r)
        self.scale=1+pos//2_100_000_000
        self.cache={}

    def bins(self,rows,right,res):
        result=[]
        width=res*self.scale
        for r in (reversed(rows) if right else rows):
            if r[4]!='W':
                break
            origin,raw=self.source[r[5]]
            a,b=int(r[6])-1,int(r[7])
            start=origin+(a-int(raw[6])+1 if raw[8]=='+' else int(raw[7])-b)
            bins=range((start+width-1)//width,(start+b-a)//width)
            if right==(r[8]==raw[8]):
                bins=reversed(bins)
            for index in bins:
                result.append(index*res)
                if len(result)==8:
                    return result
        return result

    def cells(self,a,b,res):
        a,b=sorted((tuple(sorted(a)),tuple(sorted(b))))
        key=(a,b,res)
        if key not in self.cache:
            mat={}
            # Split non-adjacent bins before requesting the sparse rectangle.
            def windows(bins):
                groups=[]
                for x in bins:
                    if not groups or x-groups[-1][-1]>res: groups.append([])
                    groups[-1].append(x)
                return groups
            for u in windows(a):
                for v in windows(b):
                    i,j=sorted((u,v))
                    regions=[f'assembly:{t[0]}:{t[-1]+res-1}' for t in (i,j)]
                    text=subprocess.check_output([self.args.java,'-Xmx2G','-Djava.awt.headless=true','-jar',
                          self.args.juicer_jar,'dump','observed','NONE',self.args.juicebox_hic,*regions,'BP',str(res)],text=True)
                    for line in text.splitlines():
                        cols=line.split()
                        if len(cols)==3 and cols[0].isdigit():
                            x,y,n=cols
                            mat[tuple(sorted((int(x),int(y))))]=float(n)
            self.cache[key]=mat
        return self.cache[key]

    def inspect(self,left,right,width):
        if width%self.scale:
            raise ValueError('Physical Hi-C bin size not divisible by assembly scale')
        res=width//self.scale
        a,b=self.bins(left,True,res),self.bins(right,False,res)
        k=min(len(a),len(b))
        if k<3:return (k,0,0,0,False)
        a,b=a[:k],b[:k]
        mat={}
        for u,v in ((a,a),(b,b),(a,b)):
            mat.update(self.cells(u,v,res))
        def score(x,y):
            get=lambda i,j:mat.get(tuple(sorted((i,j))),0.)
            return get(x,y)/max(1.,(get(x,x)*get(y,y))**.5)
        d=min(3,k-1)
        def across(u,v):
            return sum(score(u[i],v[j]) for i in range(d) for j in range(d-i))/(d*(d+1)/2)
        cross=across(a,b)
        flank=median([score(t[i],t[i+dist]) for t in (a,b) for dist in range(1,d+1) for i in range(k-dist)])
        flipped=max(across(a[::-1],b),across(a,b[::-1]))
        return k,cross,flank,flipped,flank>0 and cross>=.2*flank and cross>0 and cross>=flipped


def verified_link(left,right,fa,edges):
    if left[4]!='W' or right[4]!='W':return 0
    n=edges.get((left[5],left[8],right[5],right[8]),0)
    if not 0<n<min(row_span(left),row_span(right)):return 0
    def tip(r,is_right):
        a,b=int(r[6])-1,int(r[7])
        high=is_right==(r[8]=='+')
        if (high and b!=fa.records[r[5]][0]) or (not high and a!=0):return None
        s=fa.fetch(r[5],b-n,b) if high else fa.fetch(r[5],a,a+n)
        return s if r[8]=='+' else reverse_complement(s)
    l=tip(left,True)
    return n if l is not None and l==tip(right,False) else 0


def trim_prefix(rows,n):
    r=rows[0]
    i=6 if r[8]=='+' else 7
    r[i]=str(int(r[i])+(n if i==6 else -n))


def upgrade_v4(args, raw, assembly, metrics, genes, loci, end_hits, evidence, sunk, fa, edges, core, excluded):
    """Extend the verified baseline one placement at a time in source-component coordinates."""
    prefix=args.out_prefix
    per,markers=load_lo7(args.lo7_paf,args.lo7_markers,raw,agp_rows(args.lo7_source_agp) if args.lo7_source_agp else None)
    matrix=BoundaryMatrix(args,raw)
    origin={r[5]:(s,r) for s,rows in raw.items() for r in rows if r[4]=='W'}
    placed={origin[r[5]][0] for c in CHROMS for r in assembly[c] if r[4]=='W'}
    gene_core={g for s in placed for g in genes[s]}
    lo7={}; summaries=[]
    for s,pts in per.items():
        c,n=Counter(x[0] for x in pts).most_common(1)[0]
        pairs=[(cm,x) for ch,cm,x in pts if ch==c]
        v=(c,n,n/len(pts),len(set(cm for cm,x in pairs)),marey(pairs) or 0,median(cm for cm,x in pairs))
        lo7[s]=v
        summaries.append((s,*v))
    write_table(prefix+'.lo7_scaffolds.tsv','scaffold chromosome markers fraction distinct_cm rho median_cm'.split(),summaries)
    diagonals=[]; trials=[]; changes=[]; trims=[]
    gap=['gap','1','100','1','U','100','scaffold','yes','proximity_ligation']
    inspect_widths = (25000 * matrix.scale, 100000 * matrix.scale)
    if args.deduplicate_core_gfa_overlaps:
        for c in CHROMS:
            rows=assembly[c]; i=1
            while i<len(rows)-1:
                if rows[i][4] in ('N','U') and 100<=row_span(rows[i])<=200:
                    n=verified_link(rows[i-1],rows[i+1],fa,edges)
                    if n:
                        # Audit the proposed sequence boundary in the source Hi-C coordinates.
                        tail=[r.copy() for r in rows[i+1:]]
                        trim_prefix(tail,n)
                        scores=[matrix.inspect(rows[:i],tail,w) for w in inspect_widths]
                        for w,score in zip(inspect_widths,scores):
                            diagonals.append((c,rows[i+1][5],'core_trim',w,*score))
                        proposal=rows[:i]+tail
                        ok=all(v[-1] for v in scores) and (core_marey(proposal,c,markers) or 0)>=.96
                        trims.append((c,rows[i-1][5],rows[i+1][5],n,row_span(rows[i]),int(ok)))
                        if ok:
                            rows[:]=proposal
                            continue
                i+=1
    def exposure(s,lo,hi):
        total=0
        for r in raw[s]:
            if r[4]!='W':continue
            a,b=max(lo,int(r[1])-1),min(hi,int(r[2]))
            if a>=b:continue
            off=a-int(r[1])+1
            x=int(r[6])-1+off if r[8]=='+' else int(r[7])-off-(b-a)
            total+=sunk.overlap(r[5],x,x+b-a)
        return max(50000,total)
    round_no=0
    while True:
        round_no+=1
        changed=False
        for s,m in sorted(metrics.items(),key=lambda x:-x[1]['len']):
            if s in placed or s in excluded:continue
            d=m['dom_chr']; ng=m['n_genes']
            dup=sum(g in gene_core for g in genes[s])/max(1,ng)
            ch,n,frac,k,lr,cm=lo7.get(s,('',0,0,0,0,0))
            gr=m['gene_rho'] or 0
            pos=[v[1] for v in genes[s].values() if v[0]==d]
            dist=median(pos)/loci[d] if pos else .5
            syn='left' if dist<=.15 else 'right' if dist>=.85 else None
            arm=dup<.30 and n>=100 and frac>=.90 and k>=10 and abs(lr)>=.90 and ch==d and gr*lr>0 and syn and end_hits[s][d,syn]>=5000
            internal=ng>=25 and dup<.4 and abs(gr)>=.65 and m['dom_n']>=ng*(.80 if ch==d and n>=15 and frac>=.85 and abs(lr)>=.85 else .85)
            c,side=m['top_end']
            if arm:c,side=d,syn
            offers=[]
            if internal and d in core:
                ref,cs=core[d]
                anchors=[(bp,rp) for chrom,rp,bp,_ in genes[ref].values() if chrom==d]
                for i,r in enumerate(assembly[d][1:-1],1):
                    if r[4] not in ('N','U'):continue
                    a,b=assembly[d][i-1],assembly[d][i+1]
                    sa,ra=origin[a[5]]; sb,rb=origin[b[5]]
                    if sa!=ref or sb!=ref:continue
                    u,v=(ra,rb) if cs=='+' else (rb,ra)
                    if not bracket_gap(anchors,(int(u[1])-1,int(u[2])),(int(v[1])-1,int(v[2])),pos,cs):continue
                    mid=(int(u[2])+int(v[1])-1)//2
                    st='+' if gr>0 else '-'
                    ok,q,signal,background=evidence.insertion_support(s,ref,mid,st if cs=='+' else flip(st),calibrated=True)
                    ok=bool(ok and (k<2 or ch==d and lr*gr>0))
                    trials.append((round_no,s,d,'internal',mid,signal,background,evidence.last_trans,int(ok)))
                    if ok:offers.append((d,'internal',i,st,0))
            if c and not offers:
                rows=assembly[c]
                tip=rows[0] if side=='left' else rows[-1]
                a,b=int(tip[6])-1,int(tip[7])
                high=(side=='right')==(tip[8]=='+')
                x=fa.fetch(tip[5],max(a,b-5000),b) if high else fa.fetch(tip[5],a,min(b,a+5000))
                if tip[8]=='-':x=reverse_complement(x)
                if re.search('(?:'+('CCCTAAA' if side=='left' else 'TTTAGGG')+'){10,}',x):continue
                adj,ar=origin[tip[5]]; adj_st='+' if ar[8]==tip[8] else '-'
                st=('+' if lr>0 else '-') if arm else choose_orientation(side,m['l_telo'],m['r_telo'],gr,Counter(L=evidence.corners[s,adj]['LL']+evidence.corners[s,adj]['LR'],R=evidence.corners[s,adj]['RL']+evidence.corners[s,adj]['RR']))[0]
                cand=raw[s] if st=='+' else reverse_agp_rows(raw[s])
                ov=verified_link(cand[-1],tip,fa,edges) if side=='left' else verified_link(tip,cand[0],fa,edges)
                ls,rs=((s,st),(adj,adj_st)) if side=='left' else ((adj,adj_st),(s,st))
                q=oriented_corners(evidence,ls,rs); norm=list(q)
                if m['rep_frac']>=.35:
                    size=m['len']; win=min(size//2,args.end_window)
                    dens=[exposure(s,0,win),exposure(s,size-win,size)]
                    if st=='-':dens.reverse()
                    norm=[v/dens[i//2 if side=='left' else i%2] for i,v in enumerate(q)]
                rival=max(norm[0],norm[1],norm[3])
                cap=(m['len']>=args.min_cap_bp and m['w_rd']>=args.min_cap_rd and m['rep_frac']>=.4 and dup<(.5 if ov or (m['l_telo'] or m['r_telo']) and m['end_ratio']>=3.5 else .4) and m['end_ratio']>=3 and m['top_end_n']>=200)
                ok=arm or cap and (ov or q[2]>=150 and norm[2]>=1.2*rival)
                if arm or cap:trials.append((round_no,s,c,side,ov,q[2],max(q[0],q[1],q[3]),norm[2]/rival if rival else '',int(bool(ok))))
                if ok:offers.append((c,side,0 if side=='left' else len(rows),st,ov))
            if len(offers)!=1:continue
            c,site,i,st,ov=offers[0];rows=assembly[c]
            cand=[r.copy() for r in raw[s]] if st=='+' else reverse_agp_rows(raw[s])
            if ov:
                if site=='right':trim_prefix(cand,ov)
                else:
                    cand=reverse_agp_rows(cand);trim_prefix(cand,ov);cand=reverse_agp_rows(cand)
            left,right=rows[:i],rows[i+(site=='internal'):]
            joints=([(left,cand)] if left else [])+([(cand,right)] if right else [])
            ok=True
            for j,(a,b) in enumerate(joints):
                for w in inspect_widths:
                    score=matrix.inspect(a,b,w)
                    diagonals.append((c,s,f'{site}_{j}',w,*score));ok &= score[-1]
            proposal=left+([gap] if left and not ov else [])+cand+([gap] if right and not ov else [])+right
            mr=core_marey(proposal,c,markers)
            if ok and mr is not None and mr>=.96:
                assembly[c]=proposal;placed.add(s);gene_core.update(genes[s]);changed=True
                changes.append((c,site,s,m['len'],st,ov,f'round_{round_no}'))
        if not changed:break
    for key,header,values in [('diagonal','chromosome candidate join bin_bp bins continuity flank_median flipped pass',diagonals),
                              ('placement_trials','round scaffold chromosome site gap_mid_or_overlap signal cis_or_corner_competitor trans_or_normalized_ratio eligible',trials),
                              ('core_trims','chromosome left_component right_component overlap gap removed',trims)]:
        write_table(prefix+'.'+key+'.tsv',header.split(),values)
    return placed,changes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contigs", required=True, help="Stage 2 filtered contigs FASTA")
    parser.add_argument("--gfa", required=True, help="Stage 2 filtered p_ctg GFA")
    parser.add_argument("--yahs-fa", required=True, help="YaHS final scaffolds FASTA")
    parser.add_argument("--yahs-agp", required=True, help="YaHS final scaffolds AGP")
    parser.add_argument("--oriented-agp", required=True, help="Core 7-chr oriented AGP")
    parser.add_argument("--orientation-tsv", required=True, help="orientation.tsv from stage3 orient")
    parser.add_argument("--cds-paf", required=True, help="WN v1.0 CDS PAF against YaHS scaffolds")
    parser.add_argument("--gff", required=True, help="WN v1.0 gene GFF")
    parser.add_argument("--sunk-bed", required=True, help="SUNk BED on contigs")
    parser.add_argument("--repeats-bed", required=True, help="Repeat BED on contigs")
    contacts = parser.add_mutually_exclusive_group()
    contacts.add_argument("--juicebox-hic")
    contacts.add_argument("--hic-contacts-tsv", help="Sparse observed NONE dump: bin_start bin_start count")
    parser.add_argument("--juicebox-assembly", help="Original YaHS .assembly with sibling .liftover.agp")
    parser.add_argument("--juicer-jar")
    parser.add_argument("--java", default="java")
    parser.add_argument("--hic-bin-size", type=int, default=100000)
    contacts.add_argument("--sunk-bam", default="", help="Coordinate-sorted indexed SUNk Hi-C BAM")
    parser.add_argument("--kmer-existence", default="", help="meryl-lookup -existence TSV against core chromosomes")
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--end-window", type=int, default=35_000_000)
    parser.add_argument("--gap-size", type=int, default=100)
    parser.add_argument("--min-arm-genes", type=int, default=25)
    parser.add_argument("--max-arm-dup", type=float, default=0.40)
    parser.add_argument("--min-cap-bp", type=int, default=1_000_000)
    parser.add_argument("--min-cap-rd", type=float, default=22.0)
    parser.add_argument("--min-cap-hic", type=int, default=200)
    parser.add_argument("--min-cap-ratio", type=float, default=3.0)
    parser.add_argument("--alt-gene-dup", type=float, default=0.50)
    parser.add_argument("--alt-max-rd", type=float, default=23.0)
    parser.add_argument("--alt-min-kmer", type=float, default=0.85)
    parser.add_argument("--cds-min-identity", type=float, default=0.99,
                        help="Subgenome-specific CDS identity threshold (prevents A/B homeolog cross-calling)")
    parser.add_argument("--out-prefix", required=True, help="Output prefix (writes .fa, .agp, .alt_haplotigs.fa, .contaminants.fa, .audit.tsv)")
    parser.add_argument("--exclude-scaffolds", default="", help="Comma-separated raw YaHS scaffold names")
    parser.add_argument("--lo7-paf")
    parser.add_argument("--lo7-markers")
    parser.add_argument("--lo7-source-agp",help="Layout of the aligned Lo7 reference when different from raw YaHS")
    parser.add_argument("--baseline-unplaced-audit",help="Preserve the verified baseline contaminant classification")
    parser.add_argument("--baseline-agp")
    parser.add_argument("--deduplicate-core-gfa-overlaps", action="store_true")
    args = parser.parse_args()
    if bool(args.lo7_paf)!=bool(args.lo7_markers) or (args.lo7_paf and not (args.juicebox_hic and args.juicer_jar)):
        parser.error("Lo7 mode needs marker PAF, marker table and Juicebox matrix for boundary audits")
    excluded = set(filter(None,args.exclude_scaffolds.split(",")))

    contigs_fa = Fasta(args.contigs)
    yahs_fa = Fasta(args.yahs_fa)
    yahs_agp = agp_rows(args.yahs_agp)
    oriented_agp = agp_rows(args.oriented_agp)
    sunk = Bed(args.sunk_bed)
    ctg_rd, gfa_overlaps = parse_gfa_depths_and_links(args.gfa)
    kmer_frac = parse_kmer_existence(args.kmer_existence)

    # Map core 7 chromosomes back to their winning YaHS scaffold & orientation
    core_scaf_to_chr = {}
    with open(args.orientation_tsv) as handle:
        header = handle.readline()
        for line in handle:
            cols = line.rstrip("\n").split("\t")
            if cols[-1] in {"+", "-"} and cols[1] in CHROMS:
                core_scaf_to_chr[cols[0]] = (cols[1], cols[-1])
    if len(core_scaf_to_chr) != len(CHROMS):
        raise SystemExit(f"Expected {len(CHROMS)} oriented core chromosomes, found {len(core_scaf_to_chr)}")

    scaf_len = {sc: int(rows[-1][2]) for sc, rows in yahs_agp.items()}
    contig_to_scaf = {}
    for sc, rows in yahs_agp.items():
        for r in rows:
            if r[4] == "W":
                contig_to_scaf[r[5]] = (sc, int(r[1]), int(r[2]), r[8], int(r[6]))

    # Repeat bp per contig
    rep_bp_ctg = Counter()
    r45s_bp_ctg = Counter()
    with open(args.repeats_bed) as handle:
        for line in handle:
            c, a, b, fam = line.split()
            span = int(b) - int(a)
            if fam in SATELLITE_FAMILIES or fam in RETROELEMENT_FAMILIES:
                rep_bp_ctg[c] += span
            if fam == "45S_rDNA":
                r45s_bp_ctg[c] += span

    # Subgenome-aware CDS allelic duplication analysis (rejects ~97% A/B homeologous hits)
    origins, gene_of = transcripts(args.gff)
    gene_on_core = defaultdict(set)
    gene_on_scaf = defaultdict(dict)
    raw_cds_hits = defaultdict(list)
    for hit in read_paf(args.cds_paf):
        if hit.query in origins and hit.qend - hit.qstart >= 0.8 * hit.qlen and hit.identity >= args.cds_min_identity:
            raw_cds_hits[hit.query].append(hit)
    for qid, qhits in raw_cds_hits.items():
        best_id = max(h.identity for h in qhits)
        g = gene_of[qid]
        c_ref, r_pos = origins[qid]
        for hit in qhits:
            if hit.identity + 0.004 < best_id:
                continue
            if hit.target in core_scaf_to_chr and core_scaf_to_chr[hit.target][0] == c_ref:
                gene_on_core[g].add(c_ref)
            prev = gene_on_scaf[hit.target].get(g)
            if prev is None or hit.identity > prev[3]:
                gene_on_scaf[hit.target][g] = (c_ref, r_pos, (hit.start + hit.end) // 2, hit.identity)

    # Initial telomere state of the 7 core chromosomes
    chr_rows = {c: [r.copy() for r in oriented_agp[c]] for c in CHROMS}
    end_locked = {}  # (chr, side) -> bool (True if already has terminal telomere)
    for c in CHROMS:
        first_w = next(r for r in chr_rows[c] if r[4] == "W")
        last_w = next(r for r in reversed(chr_rows[c]) if r[4] == "W")
        f_lt, f_rt = terminal_telomere_units(contigs_fa, first_w[5])
        l_lt, l_rt = terminal_telomere_units(contigs_fa, last_w[5])
        end_locked[c, "left"] = (f_lt > 0 if first_w[8] == "+" else f_rt > 0)
        end_locked[c, "right"] = (l_rt > 0 if last_w[8] == "+" else l_lt > 0)

    unplaced_scafs = [sc for sc in sorted(scaf_len, key=lambda k: -scaf_len[k]) if sc not in core_scaf_to_chr]
    cand_big_ctgs = [
        r[5] for sc in unplaced_scafs
        if len(gene_on_scaf[sc]) >= 25 or scaf_len[sc] >= args.min_cap_bp or (args.kmer_existence and kmer_frac.get(sc, 1.0) < 0.05)
        for r in yahs_agp[sc] if r[4] == "W"
    ]
    candidates = {contig_to_scaf[c][0] for c in cand_big_ctgs}
    gaps = {sc:[(int(r[1])-1+int(r[2]))//2 for r in yahs_agp[sc] if r[4] in {"N","U"}] for sc in core_scaf_to_chr}
    internal_candidates = {sc for sc in candidates if len(gene_on_scaf[sc]) >= 25}
    evidence = ContactEvidence(scaf_len, internal_candidates, candidates, gaps, args.end_window)
    measurable = None
    if args.juicebox_hic or args.hic_contacts_tsv:
        if not args.juicebox_assembly or (args.juicebox_hic and not args.juicer_jar):
            parser.error("Juicebox contacts require --juicebox-assembly and Java dumps require --juicer-jar")
        Path(args.out_prefix).parent.mkdir(parents=True, exist_ok=True)
        total_hic, end_hic, half_hic, measurable = juicebox_contacts(
            args, yahs_agp, candidates, core_scaf_to_chr, scaf_len, evidence)
    else:
        total_hic, end_hic, half_hic = query_hic_contacts(
            args.samtools, args.sunk_bam, cand_big_ctgs, contig_to_scaf, scaf_len, core_scaf_to_chr, args.end_window, evidence)


    # Precompute per-scaffold metrics
    metrics = {}
    for sc in unplaced_scafs:
        ln = scaf_len[sc]
        w_rows = [r for r in yahs_agp[sc] if r[4] == "W"]
        w_rd = sum(max(0, ctg_rd.get(r[5], 0)) * row_span(r) for r in w_rows) / ln
        sunk_bp = sum(sunk.overlap(r[5], int(r[6]) - 1, int(r[7])) for r in w_rows)
        rep_bp = sum(min(row_span(r), rep_bp_ctg[r[5]]) for r in w_rows)
        r45s_bp = sum(min(row_span(r), r45s_bp_ctg[r[5]]) for r in w_rows)
        lt, rt = terminal_telomere_units(yahs_fa, sc)
        gdict = gene_on_scaf[sc]
        n_genes = len(gdict)
        dup_genes = sum(1 for g in gdict if g in gene_on_core)
        dup_frac = (dup_genes / n_genes) if n_genes else 0.0
        dom_chr, dom_n, g_rho = "", 0, None
        if n_genes:
            by_c = defaultdict(list)
            for g, (cr, rp, sp, _) in gdict.items():
                by_c[cr].append((rp, sp))
            dom_chr, pts = max(by_c.items(), key=lambda kv: len(kv[1]))
            dom_n = len(pts)
            if dom_n >= 10:
                g_rho = rho([p[0] for p in pts], [p[1] for p in pts])
        k_frac = kmer_frac.get(sc, 1.0)
        tot_pairs = sum(total_hic[sc].values())
        eh = end_hic[sc].most_common(2)
        top_end, top_end_n = eh[0] if eh else (("", ""), 0)
        sec_end_n = eh[1][1] if len(eh) > 1 else 0
        end_ratio = (top_end_n / max(1, sec_end_n)) if top_end_n else 0.0
        metrics[sc] = {
            "len": ln, "w_rd": w_rd, "sunk_frac": sunk_bp / ln, "rep_frac": rep_bp / ln,
            "r45s_frac": r45s_bp / ln,
            "l_telo": lt, "r_telo": rt, "n_genes": n_genes, "dup_genes": dup_genes,
            "dup_frac": dup_frac, "dom_chr": dom_chr, "dom_n": dom_n, "gene_rho": g_rho,
            "kmer_frac": k_frac, "tot_hic": tot_pairs, "top_end": top_end,
            "top_end_n": top_end_n, "sec_end_n": sec_end_n, "end_ratio": end_ratio,
        }

    # Step A: Non-rye cobiont/contaminant filter (length-normalized background Hi-C threshold)
    cobionts = set()
    for sc in unplaced_scafs:
        m = metrics[sc]
        max_bg_hic = max(10, int(10.0 * m["len"] / 1_000_000))
        if (args.kmer_existence and (measurable is None or sc in measurable) and m["kmer_frac"] < 0.05 and m["sunk_frac"] >= 0.70
                and m["n_genes"] == 0 and m["tot_hic"] < max_bg_hic and m["top_end_n"] < 5):
            cobionts.add(sc)

    if args.baseline_unplaced_audit:
        cobionts={r['scaffold'] for r in read_table(args.baseline_unplaced_audit) if r['decision']=='non_rye_cobiont'}

    core = {c:(sc,st) for sc,(c,st) in core_scaf_to_chr.items()}
    arms, caps = {}, defaultdict(list)
    insertions = {}
    anchored_scafs, checks, gap_checks = set(), [], []
    reference_end = defaultdict(int)
    for c,pos in origins.values():
        reference_end[c] = max(reference_end[c],pos)

    def positions(sc, chrom):
        return [v[1] for v in gene_on_scaf[sc].values() if v[0]==chrom]

    def check(sc, strand, c, side, neighbor, chained=False):
        left,right = ((sc,strand),neighbor) if side=='left' else (neighbor,(sc,strand))
        ll,lr,rl,rr = oriented_corners(evidence,left,right)
        minimum,ratio = (100,1.5) if chained else (150,1.2)
        ok = rl>=minimum and rl>=ratio*max(ll,lr,rr)
        checks.append((sc,c,side,neighbor[0],strand,ll,lr,rl,rr,minimum,ratio,int(ok)))
        return ok

    def add_genes(sc,c):
        anchored_scafs.add(sc)
        for g in gene_on_scaf[sc]:
            gene_on_core[g].add(c)

    def refresh(sc):
        m = metrics[sc]
        m["dup_genes"] = sum(g in gene_on_core for g in gene_on_scaf[sc])
        m["dup_frac"] = m["dup_genes"]/max(1,m["n_genes"])

    def suggested(sc,c,side):
        m=metrics[sc]
        return choose_orientation(side,m["l_telo"],m["r_telo"],m["gene_rho"],half_hic[sc,(c,side)])

    eligible = [s for s in unplaced_scafs if s not in excluded and s not in cobionts]
    for sc in eligible:
        m=metrics[sc]
        c,side=m['top_end']
        if not c or m['dom_chr']!=c or end_locked[c,side] or (c,side) in arms:
            continue
        refresh(sc)
        genes=m['n_genes']
        distal = median(positions(sc,c)) / reference_end[c]
        exemption = (genes>=100 and m['dup_frac']<0.30 and m['dom_n']>=0.85*genes
                     and abs(m['gene_rho'] or 0)>=0.70 and (distal<0.5 if side=='left' else distal>0.5)
                     and m['top_end_n']>=5000 and m['end_ratio']>=1.5)
        if not (exemption or (genes>=args.min_arm_genes and m['dup_frac']<args.max_arm_dup
                and m['top_end_n']>=args.min_cap_hic and m['end_ratio']>=2)):
            continue
        st,why=suggested(sc,c,side)
        if not check(sc,st,c,side,core[c]):
            continue
        arms[c,side]=(sc,st,'arm_completion('+why+')')
        add_genes(sc,c)
        end_locked[c,side]=bool(m['l_telo'] or m['r_telo'])

    # Interstitial placements use raw core coordinates for both genes and Hi-C.
    proposals=defaultdict(list)
    for sc in eligible:
        if sc in anchored_scafs:
            continue
        refresh(sc)
        m=metrics[sc]
        c=m['dom_chr']
        if not (m['n_genes']>=25 and m['dom_n']>=0.85*m['n_genes'] and m['dup_frac']<0.40
                and abs(m['gene_rho'] or 0)>=0.65):
            continue
        raw,core_st=core[c]
        st='+' if m['gene_rho']>0 else '-'
        raw_st=st if core_st=='+' else flip(st)
        anchors=[(bp,ref) for chrom,ref,bp,_ in gene_on_scaf[raw].values() if chrom==c]
        pts=positions(sc,c)
        choices=[]
        for i,r in enumerate(yahs_agp[raw]):
            if r[4] not in {'N','U'} or not 0<i<len(yahs_agp[raw])-1:
                continue
            left,right=yahs_agp[raw][i-1],yahs_agp[raw][i+1]
            if left[4]!='W' or right[4]!='W':
                continue
            if not bracket_gap(anchors,(int(left[1])-1,int(left[2])),(int(right[1])-1,int(right[2])),pts,core_st):
                continue
            mid=(int(r[1])-1+int(r[2]))//2
            ok,q,signal,bg=evidence.insertion_support(sc,raw,mid,raw_st)
            gap_checks.append((sc,raw,mid,raw_st,*[q[k] for k in ('LL','LR','RL','RR')],signal,bg,int(ok)))
            if ok:
                choices.append((i,mid))
        if len(choices)==1:
            i,mid=choices[0]
            dest=i if core_st=='+' else len(yahs_agp[raw])-1-i
            proposals[c,dest].append((sc,st,mid))
    for (c,i), options in proposals.items():
        if len(options)==1:
            sc,st,mid=options[0]
            insertions[c,i]=(sc,st,mid)
            add_genes(sc,c)

    def terminal(obj, right):
        sc,st=obj
        rows=yahs_agp[sc]
        r=rows[-1] if right==(st=='+') else rows[0]
        return r[5],r[8] if st=='+' else flip(r[8])

    def overlap(neighbor, candidate, side):
        a,b=(neighbor,candidate) if side=='right' else (candidate,neighbor)
        first,second=terminal(a,True),terminal(b,False)
        n=gfa_overlaps.get((*first,*second),0)
        if not n:
            return 0
        def endseq(obj,right):
            sc,st=obj
            size=scaf_len[sc]
            if n>=size:
                return ''
            lo=size-n if right==(st=='+') else 0
            seq=yahs_fa.fetch(sc,lo,lo+n)
            return seq if st=='+' else reverse_complement(seq)
        suffix=endseq(a,True)
        return n if suffix and suffix==endseq(b,False) else 0

    for sc in eligible:
        if sc not in anchored_scafs:
            refresh(sc)
    for c in CHROMS:
        for side in ('left','right'):
            if end_locked[c,side]:
                continue
            neighbor=arms.get((c,side),core[c])[:2]
            pool=[s for s in eligible if s not in anchored_scafs and metrics[s]['top_end']==(c,side)]
            # Try exact two-cap chains before individual placements.
            def possibilities(adj, chained):
                opts=[]
                for sc in pool:
                    if sc==adj[0]:
                        continue
                    m=metrics[sc]
                    st,why=suggested(sc,c,side)
                    ov=overlap(adj,(sc,st),side)
                    telo=max(m['l_telo'],m['r_telo'])
                    ordinary=m['dup_frac']<args.max_arm_dup
                    relaxed=(m['len']<15_000_000 and m['rep_frac']>=0.40 and telo>=10 and m['dup_frac']<0.50
                             and (ov or (m['top_end_n']>=1000 and m['end_ratio']>=3.5)))
                    if not ((ordinary or relaxed) and m['len']>=args.min_cap_bp and m['w_rd']>=args.min_cap_rd
                            and (m['rep_frac']>=0.4 or m['n_genes']>=5) and ((relaxed and ov) or (m['top_end_n']>=args.min_cap_hic
                            and m['end_ratio']>=args.min_cap_ratio))):
                        continue
                    if not check(sc,st,c,side,adj,chained):
                        continue
                    opts.append(((bool(telo and m['end_ratio']>=3.5),m['top_end_n'],sc),sc,st,ov,why))
                return sorted(opts,reverse=True)
            opts=possibilities(neighbor,(c,side) in arms)
            selected=opts[:1]
            for proximal in opts:
                _,sc,st,_,_=proximal
                if metrics[sc]['l_telo'] or metrics[sc]['r_telo']:
                    continue
                distal=next((x for x in possibilities((sc,st),True) if x[3]),None)
                if distal:
                    selected=[proximal,distal]
                    break
            for _,sc,st,ov,why in selected:
                caps[c,side].append((sc,st,ov,'subtelo_cap('+why+')'))
                add_genes(sc,c)
    for sc in eligible:
        if sc not in anchored_scafs:
            refresh(sc)
    gap_row = lambda n: ["chr","0","0","0","U",str(n),"scaffold","yes","proximity_ligation"]

    def oriented_scaf_rows(sc, strand, trim_left_bp=0, trim_right_bp=0):
        raw = [r.copy() for r in yahs_agp[sc]]
        rows = raw if strand == "+" else reverse_agp_rows(raw)
        if trim_left_bp > 0:
            r0 = rows[0]
            assert r0[4] == "W" and row_span(r0) > trim_left_bp
            if r0[8] == "+":
                r0[6] = str(int(r0[6]) + trim_left_bp)
            else:
                r0[7] = str(int(r0[7]) - trim_left_bp)
        if trim_right_bp > 0:
            rl = rows[-1]
            assert rl[4] == "W" and row_span(rl) > trim_right_bp
            if rl[8] == "+":
                rl[7] = str(int(rl[7]) - trim_right_bp)
            else:
                rl[6] = str(int(rl[6]) + trim_right_bp)
        return rows

    extension_records=[]
    for c in CHROMS:
        for (chrom,i),(sc,st,mid) in sorted(insertions.items(),reverse=True):
            if chrom!=c:
                continue
            if chr_rows[c][i][4] not in {'N','U'}:
                raise ValueError(f'Core AGP gap mismatch {c} row {i}')
            chr_rows[c][i:i+1]=[gap_row(args.gap_size),*oriented_scaf_rows(sc,st),gap_row(args.gap_size)]
            extension_records.append((c,'internal',sc,scaf_len[sc],st,0,f'internal_gap({mid})'))
        for side in ('left','right'):
            ext=[]
            if (c,side) in arms:
                sc,st,why=arms[c,side]
                ext.append((sc,st,0,why))
            ext.extend(caps[c,side])
            for sc,st,ov,why in ext:
                rows=oriented_scaf_rows(sc,st,ov if side=='right' else 0,ov if side=='left' else 0)
                gap=[] if ov else [gap_row(args.gap_size)]
                chr_rows[c]=rows+gap+chr_rows[c] if side=='left' else chr_rows[c]+gap+rows
                extension_records.append((c,side,sc,scaf_len[sc],st,ov,why))

    if args.lo7_paf:
        base = agp_rows(args.baseline_agp) if args.baseline_agp else oriented_agp
        chr_rows = {c:[r.copy() for r in base[c]] for c in CHROMS}
        anchored_scafs, extension_records = upgrade_v4(args,yahs_agp,chr_rows,metrics,gene_on_scaf,reference_end,
                            end_hic,evidence,sunk,contigs_fa,gfa_overlaps,core,excluded|cobionts)
        gene_on_core.clear()
        for sc in anchored_scafs:
            for g in gene_on_scaf[sc]:gene_on_core[g].add(sc)
        for sc in unplaced_scafs:refresh(sc)
    # Step D: Classify remaining unplaced scaffolds into alt_haplotigs vs retained primary chrUn scaffolds
    alt_scafs = set()
    retained_unplaced = []
    for sc in unplaced_scafs:
        if sc in anchored_scafs or sc in cobionts:
            continue
        m = metrics[sc]
        is_gene_alt = (m["n_genes"] >= 10 and m["dup_frac"] >= args.alt_gene_dup)
        is_kmer_alt = (m["w_rd"] < args.alt_max_rd and m["kmer_frac"] >= args.alt_min_kmer and m["r45s_frac"] < 0.50)
        if is_gene_alt or is_kmer_alt:
            alt_scafs.add(sc)
        else:
            retained_unplaced.append(sc)

    # Verify zero component duplication inside primary_v2
    final_map = OrderedDict_from_pairs(
        [(c, chr_rows[c]) for c in CHROMS] + [(sc, [r.copy() for r in yahs_agp[sc]]) for sc in retained_unplaced]
    )
    seen_ctgs = set()
    for obj, rows in final_map.items():
        for r in rows:
            if r[4] == "W":
                if r[5] in seen_ctgs:
                    raise RuntimeError(f"Duplicate contig placement detected: {r[5]} in {obj}")
                seen_ctgs.add(r[5])

    prefix = Path(args.out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    write_agp_and_fasta(contigs_fa, final_map, f"{prefix}.fa", f"{prefix}.agp")

    with open(f"{prefix}.alt_haplotigs.fa", "w") as alt_out:
        for sc in unplaced_scafs:
            if sc in alt_scafs:
                write_fasta(alt_out, sc, yahs_fa.chunks(sc))

    with open(f"{prefix}.contaminants.fa", "w") as cob_out:
        for sc in unplaced_scafs:
            if sc in cobionts:
                write_fasta(cob_out, sc, yahs_fa.chunks(sc))

    # Write detailed audit tables
    write_table(
        f"{prefix}.extensions.tsv",
        ("chromosome", "side", "scaffold", "scaffold_bp", "strand", "trimmed_overlap_bp", "evidence"),
        extension_records,
    )
    if not args.lo7_paf:
        write_table(f"{prefix}.junctions.tsv", ("scaffold","chr","site","neighbor","strand","LL","LR","RL","RR","required","ratio","pass"), checks)
        write_table(f"{prefix}.gap_candidates.tsv", ("scaffold","core","gap_mid0","strand_on_raw_core","LL","LR","RL","RR","local","background","pass"), gap_checks)
    audit_rows = []
    for sc in unplaced_scafs:
        m = metrics[sc]
        if sc in anchored_scafs:
            cls = "anchored_to_chromosome"
        elif sc in cobionts:
            cls = "non_rye_cobiont"
        elif sc in alt_scafs:
            cls = "alt_haplotig"
        else:
            cls = "retained_unplaced"
        top_e = f"{m['top_end'][0]}_{m['top_end'][1]}" if m["top_end"][0] else "none"
        audit_rows.append((
            sc, m["len"], f"{m['w_rd']:.1f}", f"{m['sunk_frac']:.4f}", f"{m['rep_frac']:.4f}",
            f"{m['kmer_frac']:.4f}", m["n_genes"], m["dup_genes"], f"{m['dup_frac']:.3f}",
            m["dom_chr"] or "-", m["l_telo"], m["r_telo"], top_e, m["top_end_n"],
            f"{m['end_ratio']:.2f}", cls,
        ))
    write_table(
        f"{prefix}.unplaced_audit.tsv",
        ("scaffold", "bp", "mean_rd", "sunk_frac", "repeat_frac", "k31_core_frac",
         "genes", "dup_genes", "dup_gene_frac", "dom_chr", "l_telo", "r_telo",
         "top_hic_end", "top_hic_pairs", "hic_end_ratio", "decision"),
        audit_rows,
    )


def OrderedDict_from_pairs(pairs):
    d = {}
    for k, v in pairs:
        d[k] = v
    return d


if __name__ == "__main__":
    main()
