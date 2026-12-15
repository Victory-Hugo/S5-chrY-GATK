# 🧬 chrY Joint Genotyping

基于 GATK 的人类 Y 染色体**联合分型**流程，支持 **GRCh37** 和 **GRCh38**、单倍体变异检测及大规模样本并行分析。
支持如下2种模式：

1. BAM → GVCF → VCF（联合分型）
2. 已有 GVCF → VCF（联合分型）

**分析流程：** HaplotypeCaller → **ReblockGVCF** → **GenomicsDBImport** → **GnarlyGenotyper**

❗本套流程相较于传统 GATK 联合分型流程（GenotypeGVCFs）**大幅提高了合并速度**。

## 📦 1. 软件与依赖

| 软件 | 版本 |
|---|---|
| GATK | 4.6.2.0 |
| Eclipse Temurin JDK | 17.0.21.1 |

本目录已包含 GATK、JDK、参考基因组及区域定义所需数据，支持离线运行。

Conda 环境另需安装 `samtools`、`bcftools`、`bedtools`、`parallel`、`pysam` 和 `tomli`。

## 📂 2. 输入文件

| 文件 | 内容 |
|---|---|
| `meta/1-chrY-BAM-path.txt` | 样本 ID、BAM 绝对路径 |
| `meta/2-GVCF-path.txt` | 样本 ID、GVCF 绝对路径 |

均为两列 TSV 文件。BAM 和 GVCF 须建立索引，样本名称须与文件内部记录一致。

## ⚙️ 3. 参数配置

配置文件：

- `conf/1-haplotype-caller.toml`
- `conf/2-joint-genotype.toml`

| 参数 | 说明 |
|---|---|
| `build` | `GRCh37`（Y）或 `GRCh38`（chrY） |
| `mode` | `accessible`（默认）或 `full` |
| `custom_bed` | 自定义区域，优先于 `mode` |
| `jobs` | 并行任务数 |
| `threads` | 单任务线程数 |
| `java_mem` | 单任务 Java 内存 |
| `shard_count` | 联合分型区域分片数 |
| `batch_size` | GenomicsDBImport 批次大小 |

两个步骤的参考基因组与区域参数须保持一致。

## 🚀 4. 运行流程

### 4.1 初始化

`bash pipe/0-setup.sh`

- 检查软件与参考基因组。
- 建立缺失的参考基因组索引。
- 构建高可信区域与全染色体区域。
- 生成区域统计及坐标转换质控报告。

### 4.2 单样本变异检测

`bash pipe/1-haplotype-caller.sh`

- 自动检查 BAM、参考基因组及 BED 的兼容性。
- 使用 HaplotypeCaller 进行单倍体变异检测（`-ploidy 1 -ERC GVCF`）。
- 使用 ReblockGVCF 压缩 GVCF 并生成 `QUALapprox`。

📁 输出：`output/result/1-haplotype-caller/<build>/<mode>/`

### 4.3 联合分型

`bash pipe/2-joint-genotype.sh`

- 自动检查 GVCF 兼容性。
- 区域分片及并行 GenomicsDBImport。
- 使用 GnarlyGenotyper 联合分型。
- 合并各分片 VCF，清理临时数据库。

📁 输出：`output/result/2-joint-genotype/<build>/<mode>/chrY.joint.vcf.gz`

💡 **已有 GVCF 时可直接运行步骤 4.3。** GVCF 须采用相同参考基因组，经过单倍体 HaplotypeCaller 和 `ReblockGVCF -do-qual-approx` 处理，覆盖目标区域并建立索引。

## 🎯 5. 分型区域

| 参考基因组 | accessible | full |
|---|---:|---:|
| GRCh37 | 10.36 Mb | 22.88 Mb |
| GRCh38 | 10.37 Mb | 23.64 Mb |

- **accessible**：Poznik 高可信可调用区域，排除 PAR 和 N 区域，推荐用于群体遗传学及系统发育分析。
- **full**：全部非 N、非 PAR 区域。
- **custom_bed**：用户自定义分析区域。

GRCh38 高可信区域由 GRCh37 原生坐标经 UCSC chain 转换获得，通过双向坐标转换及参考序列一致性验证，成功映射比例为 **99.23%**。映射比例低于 99% 时初始化失败。

## 📊 6. 流程验证

使用 GIAB 两组父子样本（HG002、HG003、HG005、HG006），在约 10× 测序深度下进行验证。

| 验证指标 | accessible | full |
|---|---:|---:|
| GRCh37 父子基因型一致率 | 99.0–99.7% | 78.6–80.5% |
| GRCh38 父子基因型一致率 | 98.5–99.6% | 72.1–75.3% |
| 同一样本跨参考版本一致率 | 100% | 95.5–97.5% |
| GnarlyGenotyper 与 GenotypeGVCFs 共有位点一致率 | 100% | 100% |

✅ 所有区域与坐标检查通过。

✅ 单分片与多分片结果一致（GATK 随机调整的 `AS_QD` 除外）。

✅ GnarlyGenotyper 减少了低支持度、疑似假阳性变异。

**推荐默认使用 accessible 模式。**

## ⏱️ 7. 运行性能

测试环境：4 个样本，24 核 CPU，约 10× 测序深度。单位为秒。

| 参考基因组 | 模式 | 单样本检测 | 联合分型 |
|---|---|---:|---:|
| GRCh37 | accessible | 42 | 16 |
| GRCh37 | full | 189 | 17 |
| GRCh38 | accessible | 39 | 20 |
| GRCh38 | full | 218 | 22 |

full 模式的区域长度约为 accessible 的 2.2 倍，单样本变异检测耗时为其 4.5–5.6 倍。

资源配置建议：

- `jobs × threads` ≤ CPU 核数。
- `jobs × java_mem` 应低于可用内存，并预留额外内存。
- 大规模联合分型推荐每 1 Mb 设置一个分片。

## 📚 8. 软件与数据来源

| 资源 | 来源 |
|---|---|
| GATK | [Broad Institute](https://github.com/broadinstitute/gatk/releases/tag/4.6.2.0) |
| JDK | [Eclipse Adoptium](https://adoptium.net/) |
| GRCh37 hs37d5 | [1000 Genomes Project](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/phase2_reference_assembly_sequence/) |
| GRCh38 analysis set | [NCBI](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/) |
| chrY 高可信区域 | [Poznik et al., 2013, Science](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/supporting/chrY/chrY_callable_regions.20130802.bed) |
| 坐标转换 | [UCSC liftOver](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/) |
| PAR 区域 | [GIAB Genome Stratifications v3.6](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/) |

📅 资源获取日期：2026-12-15。