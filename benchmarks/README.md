# Assembly and annotation benchmarks | 组装及注释比较

All plotted values are derived from the project tables. The comparison is against the supplied WEW_new chromosome sequences. WEW_new coding landmarks were used in orientation, so physical marker order is a consistency check with shared reference information. The unplaced fraction is present only in the full v2 comparison.

| Table | Question | Machine-readable data |
|---|---|---|
| [1 · Global metrics](Table1_Global_Quality_Benchmark_v2_vs_NG2026.md) | Which changes remain under matched sequence scope? | [TSV](Table1_Global_Quality_Benchmark_v2_vs_NG2026.tsv) |
| [2 · Chromosomes](Table2_Per_Chromosome_T2T_Telomere_Centromere_QV.md) | Where are gaps, telomeres, CENH3 peaks and genes? | [TSV](Table2_Per_Chromosome_T2T_Telomere_Centromere_QV.tsv) |
| [3 · Evidence](Table3_Gap_Closure_DualTech_Audit_Summary.md) | Which retained edits required ONT review? | [TSV](Table3_Gap_Closure_DualTech_Audit_Summary.tsv) |
| [4 · Annotation](Table4_Annotation_and_Repeat_Breakdown.md) | How much repeat and coding sequence was annotated? | [TSV](Table4_Annotation_and_Repeat_Breakdown.tsv) |

### Figure guide

1. **Continuity.** Rows show each assembly in its own physical coordinates. Red ticks are N-runs. Retained event positions were lifted from verified to polished coordinates. Upper and lower ticks are not a one-to-one alignment of gaps. The secondary columns use the 5-kb telomere convention.
2. **Quality.** Contig spans were split at N-runs. Merqury chromosome QV comes from pooled 21-mer occurrence counts, not the mean of chromosome QVs. The chr1A coverage panel uses 40 distinct 1-kb bins around the original left cut. It shows all qualifying HiFi alignments and the subset of competitive ONT molecules spanning both anchors.
3. **Repeats and marker positions.** Repeat bases were unioned within class and divided by actual bin length. CENH3 is the mean normalized enrichment in observed 100-kb bins. The two marker panels show 50,402 same-chromosome placements from 50,524 probes. Per-marker physical coordinates are encoded in the marker names. The legacy column named cm is not used as a linkage map.
4. **Annotation.** Final HC membership is assigned after two rounds of fold-specific processing and non-overlap filtering. The counts for internal edits, junctions and attached regions overlap. The terminal panel describes the right end of chr3A.
5. **Expression.** The 10-library dyad classification and nine-library sensitivity analysis are distinct. The public comparison uses the legacy annotation and excludes the ten overlapping samples. The divergent chr1B pair is co-detected in a subset of public samples. See the [analysis](../rnaseq_insights/RNASEQ_BIOLOGICAL_DISCOVERIES_REPORT.md).

每张图均有可编辑标签的 SVG、PDF 和 300 dpi PNG。[图表目录](figures/) · [原始计量与汇总输入](source_data/) · [绘图代码](../methods/pipeline_scripts/release/figures.py)
