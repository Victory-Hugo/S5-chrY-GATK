# 🧬 1-判断男女

基于 `samtools idxstats` 统计染色体比对读段密度，推断样本遗传性别，并提取男性样本的 chrY BAM，供后续 GATK 联合分型使用。

## 📂 1. 输入文件

`meta/1-BAM-path.txt`：两列 TSV，分别为样本 ID 和 BAM 绝对路径。

- BAM 须建立 BAI 索引。
- 自动兼容 GRCh37（`X`、`Y`）和 GRCh38（`chrX`、`chrY`）。

## ⚙️ 2. 参数配置

配置文件：`conf/1-sex-check.toml`

根据 Y 染色体与常染色体的读段密度比值（Y/A）判定性别。

| Y/A | 判定结果 |
|---|---|
| ≥ 0.05 | male |
| ≤ 0.02 | female |
| 0.02–0.05（不含边界） | ambiguous |

判定阈值支持自定义，`runtime.jobs` 控制并行任务数（默认 4）。

## 🚀 3. 运行流程

`bash pipe/1-sex-check.sh`

- 统计各染色体比对读段数及相对密度。
- 自动判定样本性别。
- 提取男性样本的 chrY BAM，完成排序、索引及 Read Group 设置。
- 通过 `parallel --bar` 实时显示运行进度。

## 📁 4. 输出结果

输出目录：`output/result/1-sex-check/`

| 文件 | 内容 |
|---|---|
| `sex_qc.tsv` | 样本信息、染色体读段数、X/A、Y/A 及性别判定结果 |
| `chrY_bam/<sample>.chrY.bam` | 男性样本 chrY BAM |
| `chrY_bam/<sample>.chrY.bam.bai` | BAM 索引 |

输出 BAM 包含标准 Read Group 信息（`ID` 和 `SM`），可直接用于 GATK。

## 📊 5. 流程验证

使用 GIAB HG001–HG006 样本进行验证。

| 指标 | 男性 | 女性 |
|---|---:|---:|
| X/A | ≈ 0.51 | ≈ 0.99 |
| Y/A | 0.19–0.21 | ≈ 0.01 |

✅ 男女性别判定具有明显区分度。

✅ 自动兼容两种参考基因组的染色体命名。

✅ 输出 BAM 可直接用于下游 chrY 变异检测。

女性样本中少量 chrY 比对读段主要来源于 PAR 和 X 染色体同源区域的错误比对。