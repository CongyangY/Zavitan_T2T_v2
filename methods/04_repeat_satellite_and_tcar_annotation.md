# 04　Repeat and gene annotation | 重复序列与基因注释

### Whole-chromosome masking

RepeatMasker 4.2.2 with RMBlast 2.14.1+ searched a reused set of 5,328 Zavitan HiTE consensus sequences, `confident_TE.cons.fa`. Jobs were complete chromosomes with `-gff -lib lib.fa`. The combined table reports 9,274,976,075 masked bases out of 10,438,801,680, including simple and low-complexity sequence. Interspersed repeats account for 8,982,270,403 bp. TE context uses the RepeatMasker class column, not the sum of all masked categories. LTR and DNA coverage was unioned separately within each upstream and downstream 5-kb flank.

### Tandem repeats

TRASH and TRF-mod ran independently from gene prediction. A 10-Mb core had a 50-kb halo on either side. Isolated processes ran at reduced scheduling priority with a 64-MiB stack and one numerical thread. The cgroup v2 scope allowed 144 GiB, zero swap and 44 CPU equivalents. Each worker had a 4-GiB limit. Unsuccessful cores were retried at 5 Mb, 1 Mb and 250 kb. TRASH used one R worker and random seed 47. Its array join required continuation across the boundary and the same inferred period. The longest corresponding piece supplied consensus and score. Long TRF calls were reassessed in seam windows. Alternative periods can overlap. Covered bases were unioned separately per tool.

两种方法的核心窗口都覆盖全部 10,438,801,680 bp。TRASH 的 28 次超时、TRF 的 35 次超时和 3 次内存超限均有分块记录。最终分别有 1,118 和 1,123 个主窗口，TRF 另有 38 个边界窗口。区域并集分别为 283,152,606 bp 和 536,785,541 bp。两种方法可能重复标注同一片段。

### Gene evidence

Ten local paired-end libraries were aligned to the polished chromosomes by HISAT2 and assembled by StringTie. A separate `-e` input used 217,202 transcripts already assembled from 153 public libraries and the ten local libraries. Sequential ZEST identifiers replaced annotated FASTA headers. EviAnn mapped these transcript sequences using minimap2 splice:hq and treated them as tissue0. The EST set includes local material. It supplies annotations, not an additional independent RNA library. Local Triticeae proteins and Swiss-Prot were supplied through `-p` and `-s`. Helixer used the land-plant weights on each chromosome independently. The inputs and models were already installed.

### Reconciliation and fusion

Each backbone was audited separately. T-CAR v0.6.2 applied monocot neural reconciliation, followed by A-to-B and B-to-A coupling, exchanging chromosome groups 1–3 and 4–7 between the two folds. Valid donors were restricted to 30–8,192 aa. The homology screen used DIAMOND, ≥50% identity, ≥70% coverage on each side and E ≤10⁻¹⁰. The strict full-length chain test was not supplied. All retained canonical models are tier B. The tier cannot be interpreted as direct full-length transcript confirmation.

| Track | Input | Reconciled | Coupled | Tier B | Retained |
|---|---:|---:|---:|---:|---:|
| EviAnn | 103,686 | 87,393 | 88,006 | 51,621 | 51,621 |
| Helixer | 183,512 | 116,690 | 116,749 | 55,753 | 6,622 |

The fusion retained valid coding sequences ≥90 bp from EviAnn and ≥150 bp from Helixer, accepting Helixer additions only without a CDS overlap against the primary set. The result has 58,243 gene records and one canonical transcript per record. Compleasm recovered 6,181 of 6,282 Poales markers in the protein set. Counts of duplicated markers describe this tetraploid proteome and do not directly measure redundant annotations.

[Repeat handling](pipeline_scripts/stage6_repeat.sh) · [Tandem merge](pipeline_scripts/tandem47_merge.py) · [Fusion](pipeline_scripts/06_repeat_and_tcar_anno.sh) · [Quantification](pipeline_scripts/release/count.sh)
