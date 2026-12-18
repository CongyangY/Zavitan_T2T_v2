# 01　Read QC and graph assembly | 数据质控与组装

### Input pools

| Library or selection | Reads | Bases | Use |
|---|---:|---:|---|
| HiFi after adapter exclusion | 48,312,716 | 632,576,068,109 | Whole-genome depth and polishing |
| Clean HiFi ≥12 kb | 26,429,790 | 481,521,002,061 | Assembly |
| All ONT | 13,244,018 | 327,421,757,421 | Available molecule pool |
| ONT ≥10 kb | 7,036,784 | 305,391,143,425 | hifiasm input |
| ONT ≥30 kb | 3,792,428 | 245,861,420,911 | Long-read bridge search |

各长度组互相嵌套，不得相加。接头筛查覆盖 48,316,047 条 HiFi 原始读段，剔除 3,331 条。其中 ≥12 kb 的 26,430,603 条里剔除 813 条。

### Adapter exclusion

The C++17 scanner uses exact 16-mer seeds and tests both orientations of the SMRTbell adapter NGB00972.1 and C2 primer NGB00973.1. Minimum aligned lengths are 44 and 34 bp, respectively, with at most one edit. Any qualifying internal or terminal hit places the read name on a blocklist. The same exclusions apply to the full-depth validation pool. The ≥12-kb retained yield divided by 10.5 Gb gives the rounded homozygous coverage setting of 46.

### Graph construction

The completed hifiasm 0.25.0-r726 run used `-t 104 -f38 -l0 --hg-size 10500m --hom-cov 46 --telo-m CCCTAAA --ul-rate 0.12 --ul-cut 30000`, with the ≥10-kb ONT file passed to `--ul` and clean HiFi ≥12 kb as the positional input. Hi-C enters the subsequent scaffolding stage. The exported command follows the successful run log. The earlier attempt including Hi-C in hifiasm stopped before completion.

### Organelle filter

Contigs from each graph were evaluated against organelle references using alignments with ≥98% identity. An independently assembled segment was removed if it was shorter than 500 kb, had no run of ≥10 canonical telomeric units and had ≥95% qualifying coverage against an organelle. The primary graph retained 1,037 segments and excluded 86. Retained segment sequences were checked during GFA filtering and links were retained only between surviving segments. The unitig graph was filtered separately. This criterion retains long nuclear segments containing short organelle-derived inserts.

可复用代码见 [读段处理](pipeline_scripts/01_prep_reads_and_yak.sh)、[组装](pipeline_scripts/02_run_assemblies.sh) 和 [GFA 筛选](pipeline_scripts/hphase_port/stage2_organelle_filter.py)。
