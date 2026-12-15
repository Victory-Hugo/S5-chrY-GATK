# 🧬 chrY-GATK

基于 GATK 的人类 Y 染色体变异检测与联合分型流程，支持 **GRCh37** 和 **GRCh38**，适用于大规模群体遗传学及父系系统发育研究。

## ✨ 主要功能

- 🧑 自动推断样本遗传性别并提取男性样本的 chrY BAM。
- 🌐 支持 GRCh37、GRCh38 及自定义分型区域。
- 🧬 支持单倍体变异检测、GVCF 压缩及联合分型。
- ⚡ 支持多样本、多区域并行计算。
- 🛡️ 自动检查输入文件与参考基因组的兼容性。
- 📦 支持本地资源配置及离线运行。

## 🗂️ 项目结构

| 模块 | 功能 |
|---|---|
| [1-判断男女](./1-判断男女/README.md) | 性别推断及 chrY BAM 提取 |
| [2-Haplotype-Caller](./2-Haplotype-Caller/README.md) | 单样本变异检测及联合分型 |

**分析流程：**

BAM → 性别判定 → chrY BAM → HaplotypeCaller → ReblockGVCF → GenomicsDBImport → GnarlyGenotyper → VCF

## 📦 软件依赖

| 软件 | 版本 |
|---|---|
| GATK | 4.6.2.0 |
| Eclipse Temurin JDK | 17.0.21.1 |

## 🚀 快速开始

### Step 1. 性别判定及 chrY 提取

准备 `1-判断男女/meta/1-BAM-path.txt`，包含样本 ID 和 BAM 绝对路径。

```bash
cd 1-判断男女
bash pipe/1-sex-check.sh
```

### Step 2. 单样本变异检测

准备 `2-Haplotype-Caller/meta/1-chrY-BAM-path.txt`，在 `conf/` 中设置参考基因组、分型区域及计算资源。

```bash
cd ../2-Haplotype-Caller
bash pipe/0-setup.sh
bash pipe/1-haplotype-caller.sh
```

### Step 3. 联合分型

准备 `meta/2-GVCF-path.txt`。

```bash
bash pipe/2-joint-genotype.sh
```

💡 已有兼容的 reblock GVCF 时，可跳过性别判定及单样本变异检测，直接进行联合分型。首次运行须完成初始化。

## 🎯 分型区域

| 模式 | GRCh37 | GRCh38 |
|---|---:|---:|
| `accessible` | 10.36 Mb | 10.37 Mb |
| `full` | 22.88 Mb | 23.64 Mb |
| `custom_bed` | 自定义 | 自定义 |

- **accessible**：Poznik 高可信可调用区域，默认推荐。
- **full**：全部非 N、非 PAR 区域。
- **custom_bed**：用户自定义分型区域。

## 📊 流程验证

基于 GIAB 样本，在约 10× 测序深度下完成验证。

| 验证指标 | accessible | full |
|---|---:|---:|
| 父子基因型一致率 | 98.5–99.7% | 72.1–80.5% |
| 跨参考版本一致率 | 100% | 95.5–97.5% |
| GnarlyGenotyper 与 GenotypeGVCFs 共有位点一致率 | 100% | 100% |

✅ GRCh37 与 GRCh38 坐标兼容性验证通过。

✅ 单分片与多分片基因型一致。

✅ 推荐群体遗传学及系统发育研究使用 `accessible` 模式。

## 📁 主要输出

| 文件 | 内容 |
|---|---|
| `sex_qc.tsv` | 性别判定及质量控制 |
| `*.chrY.bam` | 男性样本 Y 染色体比对文件 |
| `*.g.vcf.gz` | 单样本 GVCF |
| `chrY.joint.vcf.gz` | 多样本联合分型 VCF |

## 📖 详细文档

- [性别判定与 chrY 提取](./1-判断男女/README.md)
- [变异检测与联合分型](./2-Haplotype-Caller/README.md)

各模块 README 包含详细的参数配置、运行说明、数据来源及验证结果。