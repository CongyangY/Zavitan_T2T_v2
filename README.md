# Zavitan | TdZav_T2T_v2

[GitHub · CongyangY/Zavitan_T2T_v2](https://github.com/CongyangY/Zavitan_T2T_v2) · [Data license · CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

[Zenodo · 10.5281/zenodo.25368623](https://doi.org/10.5281/zenodo.25368623) · [Figshare · 10.6084/m9.figshare.35387950](https://doi.org/10.6084/m9.figshare.35387950)

**野生二粒小麦近端粒到端粒组装与基因注释**

**A near telomere-to-telomere reference for wild emmer wheat**

[Methods · 方法](methods/README.md) · [Annotation · 注释](annotation/) · [Benchmarks · 比较](benchmarks/README.md) · [Expression · 表达分析](rnaseq_insights/RNASEQ_BIOLOGICAL_DISCOVERIES_REPORT.md) · [Reconstruction · 重建](#reconstruction) · [Checksums · 校验](MANIFEST_CHECKSUMS.tsv)

Zavitan is an allotetraploid wild emmer wheat (AABB). This reference contains 14 chromosome sequences and 662 unplaced records. **chr1A** has telomeric repeats at both ends and no internal gap. Each of chr5A, chr6A and chr7A has one gap. The annotation combines EviAnn and Helixer through T-CAR v0.6.2, yielding **58,243 high-confidence (HC) genes** on the chromosomes.

与 WEW_new 的 14 条主染色体相比，v2 的内部缺口从 260 个减至 219 个，14 条染色体均未增加。两版的端粒计数、CENH3 峰与质量值见[逐染色体表](benchmarks/Table2_Per_Chromosome_T2T_Telomere_Centromere_QV.md)。全组装仍含 91.68 Mb 未挂载序列，只有 chr1A 达到本项目的无缺口双端粒标准。

| Measure · 指标 | WEW_new | TdZav_T2T_v2 |
|---|---:|---:|
| Anchored sequence · 主染色体长度 | 10,448,497,799 bp | 10,438,801,680 bp |
| Contig N50 · 连续性 | 111.93 Mb | 120.46 Mb |
| N-runs on chromosomes · 染色体缺口 | 260 | 219 |
| Merqury QV · 14 条染色体合并计算 | 46.9034 | 47.1679 |
| Merqury QV · 各自全部序列 | 46.9034 (14) | 44.2127 (676) |
| Genome Compleasm · 基因组完整性 | 99.6975% | 99.7135% |

The 14-chromosome comparison contains 268,255 fewer assembly 21-mer occurrences absent from the survey set. Both the number of missing occurrences and the total number of tested positions changed. The [full benchmark](benchmarks/Table1_Global_Quality_Benchmark_v2_vs_NG2026.md) gives both denominators. The 142 retained edits (73 supported by HiFi and 69 retained after competitive ONT mapping) refer to the v2 assembly process. They include one terminal junction. The comparison to WEW_new measures a net reduction of 41 gaps.

![Chromosomes, N-runs, telomeres and independent read evidence](benchmarks/figures/Fig1_Chromosome_Ideogram_T2T_and_GapClosure_Map.png)

## Evidence and annotation · 证据与注释

* **Assembly.** [Read filtering and graph assembly](methods/01_data_qc_and_hifiasm_assembly.md), [Hi-C scaffolding](methods/02_sunk_hic_and_hphase_superscaffolding.md) and [gap validation and polishing](methods/03_gap_closing_m85_verification_and_polishing.md) describe the completed run. The [edit audit](benchmarks/Table3_Gap_Closure_DualTech_Audit_Summary.md) separates read support by chromosome and tier.
* **Repeats and genes.** RepeatMasker masked 88.85% of the anchored bases. The [annotation table](benchmarks/Table4_Annotation_and_Repeat_Breakdown.md) includes 51,621 EviAnn-derived and 6,622 Helixer-derived HC genes. Protein Compleasm completeness was 98.39%. The [lightweight files](annotation/) include GFF3, coding sequences, proteins, model provenance and repeat summaries. [Verify their checksums](annotation/SHA256SUMS.txt) from inside that directory.
* **Figures.** [Five figures](benchmarks/figures/) are provided as SVG, PDF and 300 dpi PNG with [source tables](benchmarks/source_data/). See the [methods draft](methods/manuscript_methods_draft_CN_EN.md), [software and parameters](methods/05_software_versions_and_parameters.tsv) and [pipeline scripts](methods/pipeline_scripts/README.md).

![Contiguity, quality, repeats and read support around the chr1A join](benchmarks/figures/Fig2_MultiMetric_Assembly_Improvement_Dashboard.png)

## Expression · 转录证据

[Exon counts](rnaseq_insights/exon_raw_counts.tsv) and [TPM](rnaseq_insights/exon_TPM.tsv) cover all 58,243 genes and ten local paired-end libraries. Of 19,051 syntenic A–B dyads, 15,353 met the primary mean-expression criterion. Of these, 70.24% were balanced, 15.98% A-biased and 13.78% B-biased under a twofold threshold. The [analysis report](rnaseq_insights/RNASEQ_BIOLOGICAL_DISCOVERIES_REPORT.md) includes CDS counts, the sensitivity to a low-mapping library and comparisons to 153 public libraries quantified on the earlier reference.

chr3A 右端相对旧版多出的区段中，12 个 HC 基因有 10 个同时获得外显子和 CDS 表达支持。这里的证据支持该区段存在转录活性。内部补洞、末端拼接和旧版未匹配基因在报告中分别统计。图中的表达翻转和受体配对均为候选，尚无遗传功能验证。

![Homoeologue expression, coexpression and NB-ARC candidate distribution](benchmarks/figures/Fig5_RNAseq_Subgenome_Asymmetry_Coexpression_and_NLRs.png)

## Reconstruction

**从分染色体包重建两份原始 FASTA**　把 14 份 `TdZav_T2T_v2.chr*.fa.gz`、`TdZav_T2T_v2.unplaced.fa.gz`、`record_order.txt` 和 `genome.sha256` 放在同一目录。后两份小文件也在 [scripts](scripts/) 中。需要 Bash、Python 3 和至少 22 GB 可用空间。使用新的输出目录，原始输入不会被改写。

```bash
bash scripts/reconstruct_genome.sh /path/to/github_release_assets /path/to/new_output
```

The script restores both FASTAs, checks the [original SHA-256 values](scripts/genome.sha256) and only then moves the verified files to the output directory. The full file uses 80-base lines and includes an unplaced record between chr2A and chr2B. The chromosome-only file uses 60-base lines. Simple concatenation would change the byte stream.

| File | Records | Bases | SHA-256 of decompressed FASTA |
|---|---:|---:|---|
| `TdZav_T2T_v2.fa` | 676 | 10,530,484,459 | `de847a0f0af3abb735f9605a80f2a195683bc89edf6262d58452b92226063252` |
| `Zavitan_T2T_v2.chr.fa` | 14 | 10,438,801,680 | `82e18003bde9735ba515ab319f847ac72707a82f6771f309cb8ada93b232eae1` |

**整包使用**　也可直接解压 `TdZav_T2T_v2.genome_all.fa.gz` 或 `Zavitan_T2T_v2.chr.fa.gz`。配套的 `.fai` 对应解压后的文件。若把全集命名为 `TdZav_T2T_v2.fa`，其索引应命名为 `TdZav_T2T_v2.fa.fai`。基因与重复注释均使用主染色体坐标。GFF3 使用从 1 开始的闭区间，BED 使用从 0 开始的半开区间。

## Archive inventory · 归档清单

[GitHub Release v2.0.0](https://github.com/CongyangY/Zavitan_T2T_v2/releases/tag/v2.0.0) · [Four benchmark tables](benchmarks/README.md) · [Five figures](benchmarks/figures/)

完整组装与 14 条主染色体 FASTA、基因与重复序列注释、方法、图表和表达矩阵均列入下方清单。各平台单独提供四张 TSV 表与五张 PNG 图。

[MANIFEST_CHECKSUMS.tsv](MANIFEST_CHECKSUMS.tsv) lists byte sizes, SHA-256 and MD5 for the archive files, chromosome assets and figure materials. Identical files can appear in more than one distribution. See the [reconstruction and verification notes](scripts/PUBLISHING.md). Each archive is identified by its relative filename, byte count and both digests in the manifest.

### Attribution · 署名

Yi, Congyang ([ORCID](https://orcid.org/0000-0003-4168-8051)). TdZav_T2T_v2, near-T2T assembly and annotation of Zavitan wild emmer wheat. Institute of Genetics and Developmental Biology, Chinese Academy of Sciences and University of Chinese Academy of Sciences. The released data are provided under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Third-party software, reference data and source studies retain their original terms.
