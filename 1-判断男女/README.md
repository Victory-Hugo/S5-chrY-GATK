# 1-判断男女

## 1-sex-check

用 `samtools idxstats` 读取 BAI 中各染色体比对读段数，按读段密度（reads / 染色体长度）相对常染色体的比值判定性别，并把男性样本的 chrY 提取为独立 BAM。

- **输入**：`meta/1-BAM-path.txt`，由用户准备（两列 TSV：`sample_id`、BAM 绝对路径；BAI 与 BAM 在同一目录）
- **染色体命名**：自动识别 GRCh38（`chrX`/`chrY`）与 GRCh37（`X`/`Y`），chrY BAM 按 BAM 自身的 Y 染色体名提取
- **判定**：`Y_A_ratio ≥ 0.05` 判为 male，`≤ 0.02` 判为 female，介于两者之间判为 ambiguous（阈值在 `conf/1-sex-check.toml` 中设置）
- **运行**：`bash pipe/1-sex-check.sh`（并行数由 `runtime.jobs` 设置，默认 4，`parallel --bar` 显示进度）

### 输出 `output/result/1-sex-check/`

| 文件 | 内容 |
|---|---|
| `sex_qc.tsv` | sample_id, bam_path, y_contig, autosome_reads, chrX_reads, chrY_reads, unmapped_reads, X_A_ratio, Y_A_ratio, sex |
| `chrY_bam/<sample>.chrY.bam(.bai)` | 男性样本的 chrY 比对读段，坐标排序，含 `@RG ID/SM=<sample>`（供 GATK 使用） |

示例数据（GIAB HG001–HG006）中男性的 Y/A 为 0.19–0.21，女性约为 0.01（主要来自 PAR 与 X 同源区的错误比对），X/A 分别约为 0.51 和 0.99。
