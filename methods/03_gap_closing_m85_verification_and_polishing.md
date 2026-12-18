# 03　Closing, molecule support and polishing | 补洞、复核与抛光

### Candidate generation

Candidate joins progressed from exact or dovetail overlap and graph paths to haplotype donors, read overlaps, anchored consensus and deeper local reconstruction. The final tier also evaluated multi-source hifiasm patches and mini-assemblies with Racon-polished long reads. The event table records the specific route for each retained edit. The internal gap count changed from 360 to 182 during proposal generation. It reached 219 after verification, including restoration of unsupported joins. A proposed terminal bridge was also detached. The baseline of 260 gaps belongs to the separately assembled WEW_new comparator.

### Conditional depth verification

The clean HiFi pool was mapped with Winnowmap `-W gf.repetitive.txt -ax map-pb -I 16G`. The repetitive 15-mers came from the working reference. Mosdepth was run with `-F 3844` on complete 1-kb windows. For each boundary the window origins were spaced by 1 kb within ±20 kb. Full internal windows were also checked.

- A collapse required at least three internal windows above three times the pooled flank median while both flank medians were at most 1.5 times the chromosome median. This veto takes precedence.
- A depth deficit required adjacent windows whose larger value fell below 20% of the chromosome median. Deficit-only candidates were reviewed with ONT.
- Candidate ONT molecules were recalled from bridge evidence and sequence windows. Competitive minimap2 mapping to the complete edited genome used `-x map-ont -k 17 -w 15 -f 100 -c --secondary=no -K 2G -I 24G`. The 327.422-Gb ONT pool describes input availability. The competition step used 19,706 candidate identifiers.
- A primary alignment needed MAPQ ≥20 and a span reaching at least 2 kb beyond both boundaries. Match blocks from the same molecule were unioned. Both flank medians had to be ≥2, the lowest adjacent-window maximum ≥max(2, 0.20 × flank median) and the maximum internal depth ≤3 × flank median.

Of 180 edits, 73 passed directly and 69 received ONT support. Thirty-seven low-depth calls and one combined low-depth and collapse call were reverted. The 142 retained events comprise 141 internal joins and one terminal attachment. The chr1A interval [67,720,166, 67,722,684) had 17 qualifying competitive spans. Its HiFi deficit is consistent with coverage dropout. Depth profiles alone do not establish a biochemical cause.

### Polishing and coordinate conversion

After remapping to the verified assembly, NextPolish2 used filtered HiFi alignments and survey yak databases at k=21 and 31. Per-record selection required non-decreasing k-mer support and preserved internal N-runs. Eight chromosome candidates passed. Six retained the verified sequence after changes in gap structure. The final build has 219 N-runs, all 100 bp. Exact context matches or local minimap2 alignment of verified sequence against the same chromosome converted all 142 retained events to the polished coordinate frame.

端粒宽口径按末端 5 kb 内最长连续正向 CCCTAAA 或反向 TTTAGGG 统计，阈值为 10 个单元。严格比较使用距末端 1 kb 的判据。14 条主染色体与含未定位序列的全组装分别计算 QV。按同一 21-mer 数据库汇总，`QV = −10 log10[1 − (1 − absent / total)^(1/21)]`。缺失 k-mer 发生次数与独立碱基错误数含义不同。

[Evidence audit](../benchmarks/source_data/dual_technology_audit.tsv) · [Review code](pipeline_scripts/hphase_port/competitive_ont.py) · [Polishing audit](../benchmarks/source_data/chromosome_polish.tsv)
