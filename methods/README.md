# Methods | 组装与注释方法

[Project home](../README.md) · [Methods draft in Chinese and English](manuscript_methods_draft_CN_EN.md) · [Parameters and versions](05_software_versions_and_parameters.tsv)

**研究对象**　野生二粒小麦 Zavitan，AABB。输出为一套包含 A、B 亚基因组的主组装。这里只对 chr1A 使用无内部缺口且两端具有端粒重复的 T2T 判定。

| Phase | Evidence and operation | Output |
|---|---|---|
| [01](01_data_qc_and_hifiasm_assembly.md) | HiFi adapter scan, length selection, HiFi and ONT graph assembly | Nuclear contig and unitig graphs |
| [02](02_sunk_hic_and_hphase_superscaffolding.md) | Single-copy anchors, Hi-C, gene order, boundary and polarity checks | 14 oriented chromosomes and unplaced records |
| [03](03_gap_closing_m85_verification_and_polishing.md) | Local closing, conditional ONT review, consensus and gap-run checks | Full and chromosome-only FASTAs |
| [04](04_repeat_satellite_and_tcar_annotation.md) | Repeat masking, satellites, two gene backbones, reconciliation and coupling | HC annotation, repeats and QC |
| [Expression](../rnaseq_insights/RNASEQ_BIOLOGICAL_DISCOVERIES_REPORT.md) | Exon and CDS fragments, homoeolog pairs and public-library cross-checks | Matrices, evidence tables and statistical tests |

### Execution map

```text
HiFi + ONT → hifiasm → nuclear GFA → filtered Hi-C → YaHS → orientation
     → local joins → independent HiFi depth + competitive ONT review
     → eligible edits → NextPolish2 → per-record k-mer and gap checks
         ├─ full assembly and matched chromosome benchmarks
         ├─ TRASH and TRF as a separate branch
         └─ RepeatMasker + protein hints + EviAnn / Helixer
                → two T-CAR tracks → conservative fusion → expression analysis
```

### Reuse

The [source directory](pipeline_scripts/) contains project scripts, including C++17 filters, the Hphase port, cluster drivers and release analysis. The scripts document the executed modules. Regeneration from reads requires third-party programs, their databases, original inputs and local scheduling. The repository distributes derived data and code. Reconstructing either released FASTA requires only the [asset set and Python 3](../README.md#reconstruction).

在新的隔离工作目录中使用源代码。站点路径以 `/srv/zavitan` 为示例，计算节点使用 `zav-node-149`、`zav-node-51`、`zav-node-47` 三个逻辑名称，均需按本地资源替换。不要直接指向已有生产工作区。跨机传输默认经控制节点中转。只在受信任节点上按需显式启用 `ZAV_FORWARD_AGENT=1`。主要数据路径及阶段衔接见 [运行说明](pipeline_scripts/README.md)。

### Coordinate conventions

GFF3 and SAF use 1-based closed intervals. BED and edit tables use 0-based half-open intervals. A zero-length join records a junction. The depth audit uses the pre-verification reference and the [final event map](../benchmarks/source_data/verified_edits.tsv) uses polished coordinates. Annotation is restricted to the 14 named chromosomes. The chromosome-only and full FASTAs have different record order and line widths.
