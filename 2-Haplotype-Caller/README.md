# README

本文件夹针对人类的chrY的BAM文件进行GATK的Haplotype Caller分析。

## 输入

`meta/1-chrY-BAM-path.txt`：两列 TSV（`sample_id`、`bam_path`），BAM 为 `1-判断男女` 的输出 `output/result/1-sex-check/chrY_bam/<sample>.chrY.bam`（坐标排序、已建索引、含 `@RG ID/SM=<sample>`）。

## 步骤

### 0-setup（仅首次）

`bash pipe/0-setup.sh`：把固定版本的软件下载到 `bin/` 以避免版本冲突，并准备与 BAM 配套的参考基因组。

| 内容 | 位置 |
|---|---|
| GATK 4.6.2.0 | `bin/gatk/` |
| Eclipse Temurin JDK 17 | `bin/jdk/` |
| GRCh38_full_plus_hs38d1_analysis_set（与 BAM 比对所用参考一致，chrY PAR 已屏蔽）及 `.fai`/`.dict` | `data/reference/` |

### 1-haplotype-caller

`bash pipe/1-haplotype-caller.sh`：对每个 BAM 在 `chrY` 上运行 `HaplotypeCaller -ploidy 1 -ERC GVCF`，用 `parallel --bar` 并行（`runtime.jobs`，默认 4）。参数在 `conf/1-haplotype-caller.toml` 中设置。

## 输出

`output/result/1-haplotype-caller/<sample>.g.vcf.gz(.tbi)`：每个 BAM 一个 GVCF。

GVCF 覆盖整条 chrY。着丝粒附近（约 10–11.7 Mb）、扩增子区和 Yq12 异染色质边界（约 26 Mb、56 Mb）的变异主要是错配产生的假阳性，下游联合分型后应限定在 Y 染色体特异区中可调用的区域。在示例数据（约 5×）的 X 简并区，两人都有可靠基因型（GQ ≥ 20）的 ALT 位点中，父子一致率约 86%，跨家系约 22%。
