# 02　SUNk anchoring and chromosome placement | 染色体挂载

### Hi-C selection

Single-copy 31-mers in the primary contigs defined anchor intervals. Chromap Hi-C mappings were grouped by normalized query name and screened with the SUNk filter. Of 725,236,846 input names, 272,590,508 pairs were retained. YaHS 1.2.2 used BAM input, GATC, MAPQ 1, telomere motif CCCTAAA and `--no-contig-ec`. Single-copy anchoring reduces ambiguous contacts between closely related sequences. Rabl-type nuclear organization can still place distant loci close together in the Hi-C data.

### Orientation and possible extensions

The orientation screen used WEW_new HC coding landmarks, alignment identity ≥98.5%, and a rank-correlation magnitude threshold of 0.75, with 30-gene, 10-Mb and 80% dominance criteria. The orientation table contains a signed assignment to each of 14 chromosomes. This reference-guided step makes subsequent agreement with WEW_new partly dependent on the ordering information used.

The Hphase port evaluates four evidence classes for unresolved pieces.

1. CDS placements including alternatives test allelic duplication.
2. Core-chromosome k-mer existence and single-copy fraction distinguish shared and unique sequence.
3. End-specific Hi-C contacts and left/right polarization constrain candidate joins.
4. Telomere direction and verified GFA overlaps constrain orientation and trimming.

`BoundaryMatrix` compares local contact continuity with the within-flank median and the strongest one-sided reversal. A positive junction must reach ≥0.2 times a positive flank median and score at least as well as the reversed alternatives. The archived super-scaffold extension, core-trim and diagonal tables have headers only. These optional operations are not counted as observed corrections. The later chr5A attachment belongs to the local closing stage.

### Centromere and physical checks

Bowtie2 alignments of CENH3 and input were tallied in 100-kb bins. The enrichment statistic is `(ChIP+1)/(input+1) × total_input/total_ChIP`. At least ten ChIP hits, enrichment ≥2 and three contiguous bins define a peak. Each chromosome has multiple calls. The main cluster in Table 2 groups peaks separated by ≤5 Mb and selects the cluster with greatest summed peak width. Its span midpoint is a positional proxy. All intervals remain in [the peak table](../benchmarks/source_data/CENH3_peaks.tsv).

14 条染色体均有极性赋值和 CENH3 信号。严格单峰染色体为 0 条，不能将极性赋值写成 14 个独立单峰验证。50,524 个来自旧版物理坐标的 SUNk 探针中，50,502 个唯一定位，50,402 个位于预期染色体。它们检验物理顺序，不能作为遗传图谱或重组率测量。

[Hi-C and orientation](pipeline_scripts/hphase_port/stage3_sunk_graph_scaffold.py) · [Super-scaffolding](pipeline_scripts/hphase_port/stage3_super_scaffold.py)
