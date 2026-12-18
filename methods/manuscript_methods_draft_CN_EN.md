# Materials and methods | 材料与方法

## 中文

### 野生二粒小麦基因组组装

对 Zavitan 的 PacBio HiFi 读段进行双向接头和引物扫描，排除 3,331 条命中读段后保留 632.576 Gb。使用其中长度不小于 12 kb 的 481.521 Gb HiFi 序列和长度不小于 10 kb 的 Oxford Nanopore 序列，通过 hifiasm 0.25.0-r726 组装，设定单倍组装大小为 10.5 Gb、纯合覆盖度为 46。对核基因组组装图按片段长度、细胞器序列比对覆盖度和端粒重复进行筛选，保留通过筛选的图节点及其相互连接。

### 染色体构建与序列核验

以单拷贝 31-mer 为锚点过滤 Hi-C 联系，使用 YaHS 1.2.2 挂载。根据 WEW_new 编码区标记的分布和顺序确定染色体归属及方向。用 CENH3 免疫沉淀与输入对照在 100 kb 窗口中的标准化信号描述着丝粒富集区。综合组装图、读段重叠、供体序列和局部组装生成候选连接。以 1 kb 窗口检查 HiFi 深度，对疑似折叠的连接予以回退。对仅表现为低覆盖的候选，在完整候选组装上竞争性比对 ONT 分子，要求至少两条高质量主比对分别向两侧延伸至少 2 kb，并通过局部深度下限和峰值检查。保留 142 个连接事件。采用 NextPolish2 抛光，经 21-mer 和 31-mer 支持度及内部缺口结构审核后逐序列选择共识。用 Merqury 和离线 Compleasm 评估准确度和完整性，分别报告主染色体及包含未定位序列的结果。

### 重复序列与蛋白编码基因

使用已有 Zavitan HiTE 共识库及 RepeatMasker 4.2.2 逐染色体注释重复序列。TRASH 和 TRF-mod 采用重叠窗口独立计算并还原全局坐标。将十个本地双端 RNA 文库重新比对至主染色体，结合已有 217,202 条组装转录本、麦类蛋白及 Swiss-Prot 运行 EviAnn 2.0.2。并行应用 Helixer 0.3.8 的陆生植物模型。分别对两套预测执行 T-CAR 0.6.2 双折调和、亚基因组双向耦合和同源证据分级。在满足编码区完整性及长度要求的模型中，优先保留 EviAnn 来源模型，再补充无编码区重叠的 Helixer 来源模型。

### 表达与同源分析

对十个 RNA 文库分别以 featureCounts 2.1.1 按外显子或 CDS 并集计数，排除多重比对及多基因归属不明确的片段。按有效长度和文库深度计算 TPM。用双向唯一最优蛋白命中、对应染色体与邻近基因次序建立同源基因对。主分析排除比对率最低的 leaf1，另以全部文库和 CDS 计数进行敏感性分析。对至少一侧 TPM 达到 1 的基因对，以两倍比值界定偏向。以染色体组为单位进行符号翻转检验，用器官标签的全部 35 种划分探索方向翻转。197,906 条旧版蛋白序列按基因归并后与新模型配对，在 153 个公共文库的旧版表达量中复核。使用 Pfam 35.0 的模型特异阈值判定蛋白结构域，分别报告 NB-ARC 和具下游 LRR 证据的候选。

## English

### Genome assembly

We scanned PacBio HiFi reads from wild emmer wheat accession Zavitan for adapter and primer sequences in either orientation. Removing 3,331 reads left 632.576 Gb. We assembled 481.521 Gb of HiFi reads at least 12 kb long with Oxford Nanopore reads of at least 10 kb using hifiasm 0.25.0-r726, a 10.5-Gb genome size estimate and a homozygous depth setting of 46. We screened graph segments for organellar sequence using segment length, alignment coverage and telomeric repeats, retaining links between surviving segments.

### Chromosome construction and validation

We selected Hi-C contacts using single-copy 31-mer anchors and scaffolded contigs with YaHS 1.2.2. Coding sequence landmarks from WEW_new provided chromosome assignments and orientation. We evaluated CENH3 enrichment relative to input in 100-kb bins. Graph paths, read overlaps, donor sequences and local assemblies supplied candidate joins. We measured HiFi depth in 1-kb windows and rejected candidates with evidence of repeat collapse. For low-depth candidates without a collapse signal, we aligned candidate ONT molecules competitively against the complete edited assembly. At least two independent primary alignments with MAPQ ≥20 had to extend at least 2 kb beyond each boundary and meet local depth and peak criteria. We retained 142 edits. Following NextPolish2, we selected sequences using support at k=21 and 31 and preservation of internal gap structure. We evaluated assembly quality using Merqury and offline Compleasm, distinguishing chromosome-only and full assemblies.

### Repeats and gene annotation

We searched individual chromosomes against an existing Zavitan HiTE consensus library using RepeatMasker 4.2.2. We ran TRASH and TRF-mod in overlapping windows and reconciled boundary calls in genomic coordinates. EviAnn 2.0.2 integrated ten realigned paired-end RNA libraries, 217,202 previously assembled transcripts, Triticeae proteins and Swiss-Prot. We independently applied the Helixer 0.3.8 land-plant model. T-CAR 0.6.2 performed two-fold reconciliation, reciprocal A–B coupling and homology-based quality grading on each backbone. We retained valid EviAnn-derived models and added eligible Helixer-derived models whose coding sequences did not overlap those in the primary set.

### Expression and homoeology

We counted uniquely assignable paired fragments over gene-level exon and CDS unions separately with featureCounts 2.1.1 and normalized counts to TPM. We required reciprocal unique best protein hits on corresponding chromosomes and consistent flanking gene order. We excluded the lowest-mapping library from the primary analysis and examined sensitivity to its inclusion and to CDS-only counts. We classified dyads with at least one member at ≥1 TPM using a twofold ratio threshold. We tested directional imbalance by sign flips across seven chromosome groups and explored reversals across all 35 partitions of the organ labels. We linked the annotations through reciprocal gene-level matches after collapsing protein isoforms and evaluated expression in 153 public libraries quantified against WEW_new. We applied Pfam 35.0 gathering thresholds and distinguished NB-ARC candidates from models with additional downstream LRR evidence.
