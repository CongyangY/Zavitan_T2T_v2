# Source and execution notes | 源代码与运行条件

The snapshot contains the analysis modules used for the Zavitan project. It excludes process takeover utilities and decommissioned experiments. The six numbered scripts identify stage boundaries. The historical run also used v4/v5 refinement and distributed workers. The master script alone does not reconstruct that scheduling history.

### Site layout

Use an isolated Linux work tree. Script paths are examples and the SSH names are logical roles. Use a consistent local prefix and change the example aliases to the intended machines in a working copy. Do not run the orchestration scripts against an existing assembly. Some workers replace their own scratch files and create stage markers.

| Example | Content |
|---|---|
| `/srv/zavitan/work` | Main work directory. Copy the contents of this source directory into its `scripts/` folder. |
| `/srv/zavitan/input` | Read-only input collections. The read names and survey files are listed in Stage 01. |
| `/srv/zavitan/tools`, `/srv/zavitan/shared`, `00_env` | Third-party software. Some workers resolve tools from the executing user's existing environment. |
| `/srv/zavitan/ssd` | Fast worker storage for masking, polishing, GPU and hybrid annotation. |
| `/srv/zavitan/T-car`, `/srv/zavitan/db/mb_downloads` | T-CAR source and local reference data, including poales_odb12. |
| `zav-node-149`, `zav-node-51`, `zav-node-47` | Main host, annotation worker, and isolated tandem-repeat worker. SSH keys are never included. |

### Main stages

1. Compile the two `hphase_port/stage1_*.cpp` programs with a C++17 compiler. For example, from this directory run the loop below. Provide the two survey libraries, Hi-C, PacBio and ONT source files. Stage 02 follows the successful HiFi/ONT graph command.
2. Supply the organelle FASTA, heterochromatin probes, WEW_new chromosome reference, HC CDS and GFF in the locations specified by Stage 03. Supply CENH3 ChIP and control reads separately.
3. The local filling engine, `stage4_local_gapfill_v4.py` and `stage4_v5_deep_gapclose.py` are successive versions. The refinement entry points are `run_v4_test.sh`, `run_v5_prep_149.sh` and `run_v5_finalize_149.sh`. The latter requires the candidate evidence tables and selected reads. Verification uses `competitive_ont.py`, the m85 helpers and HiFi worker scripts. Do not use initial proposal coordinates as polished coordinates.
4. The polish scripts use BAM/CSI files, separate sequence groups, k-mer selection and per-record gap checks. Stage 06 consumes the chromosome-only FASTA and its index. Place `gpu_offline.sh` in the RNA worker's `hybrid/` directory, and provide the installed Helixer environment, weights, the reused consensus FASTA, the RNA pairs, assembled transcripts and local protein libraries. T-CAR needs its trained models and external protein evidence. The tandem driver needs its own delegated cgroup v2 scope and the corresponding TRASH installation.
5. Worker counts, absolute paths and scheduler decisions are site-specific. The snapshot includes no raw libraries, reusable credentials, model weights, system accounts or third-party software installations.

```bash
for file in hphase_port/stage1_*.cpp
do
  c++ -O3 -std=c++17 "$file" -o "${file%.cpp}"
done
```

### Rebuild the published plots without sequencing files

From the root of the released repository, use the Python packages in [the version table](../05_software_versions_and_parameters.tsv). The command below rewrites figure files in your working copy.

```bash
python3 methods/pipeline_scripts/release/figures.py
```

### Recompute expression from local inputs

`release/count.sh` expects a writable quantification directory, the HC GFF3, and the ten paired-end BAMs in `../production/`. The `pairs` file has the same order as the sample QC table. `release/read_qc.sh` uses the installed HTSlib prefix in `HTS`. The two SAF files are derived from transcript-to-gene parentage. `reduce_counts.py` writes the matrices into `reduced/`.

`homology.sh` expects the HC peptide FASTA, `WEW_new.HC.aa`, and `SWISS` pointing at the installed Swiss-Prot FASTA. `domains.sh` takes `PFAM` pointing at the uncompressed Pfam-A 35.0 library. Run `reduce_hits.py` before `classics.sh` and set `TRITICEAE` to the curated protein FASTA. The selected gene-level hits are stored in `reduced/`.

The project-level analyses use the original stage layout. Run `collect_qc.sh` with `OLD_GFF`, then `coordinates.py`, `repeats.py`, `old_genome.sh` and `other_subgenome.sh` from a sibling of the numbered stage folders. Supply `domains.tsv` for the last step. Place `derived/`, `reduced/` and `WEW_new.HC.featureCounts_output.tpm` in `.release_work/` in the project root. Keep the release tree under `release_repo/`. Run `benchmark.py`, `expression.py`, `loci.py`, `followup.py` and `figures.py` in that order. Only read the intermediate pickle created by your own local expression run.

从发布资产还原基因组或只重绘图表，无需运行跨机调度脚本。原始读段、已训练模型、完整数据库和站点环境需自行配置。
