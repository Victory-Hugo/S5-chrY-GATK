# README

本文件夹对人类 chrY BAM 进行 GATK 联合分型：HaplotypeCaller → ReblockGVCF → GenomicsDBImport → GnarlyGenotyper，支持 GRCh37 与 GRCh38。

## 输入

`meta/1-chrY-BAM-path.txt`：由用户准备，两列 TSV（`sample_id`、BAM 绝对路径）。BAM 为 `1-判断男女` 的输出 `output/result/1-sex-check/chrY_bam/<sample>.chrY.bam`：已建索引，含 `@RG SM=<sample_id>`。

## 运行参数

`conf/1-haplotype-caller.toml` 与 `conf/2-joint-genotype.toml` 各自独立，`[grch37]`/`[grch38]` 段给出参考基因组、染色体名与区域 BED 路径（0-setup 生成的位置）。`[param]` 两步须一致：

| 参数 | 取值 |
|---|---|
| `build` | `GRCh37`（hs37d5，染色体名 `Y`）或 `GRCh38`（GRCh38_full_plus_hs38d1_analysis_set，`chrY`），须与 BAM 一致 |
| `mode` | `accessible`（默认）：Poznik 可调用区域 − PAR − N；`full`：全部非 N 区段 − PAR |
| `custom_bed` | 非空时替代 `mode`；须与 `build` 同坐标、同染色体命名 |

## 本地资源与数据来源

本目录自带全部软件与参考数据，2026-12-15 获取。参考基因组由原始 gzip 转为 bgzip。

| 本地文件 | 内容 | 来源 |
|---|---|---|
| `bin/gatk/` | GATK 4.6.2.0 | https://github.com/broadinstitute/gatk/releases/download/4.6.2.0/gatk-4.6.2.0.zip |
| `bin/jdk/` | Eclipse Temurin JDK 17.0.21.1 | https://api.adoptium.net/v3/binary/latest/17/ga/linux/x64/jdk/hotspot/normal/eclipse |
| `data/reference/GRCh37/hs37d5.fa.gz` | GRCh37 + decoy（1000 Genomes Phase 2 参考，染色体名 `Y`） | https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/phase2_reference_assembly_sequence/hs37d5.fa.gz |
| `data/reference/GRCh38/GCA_000001405.15_GRCh38_full_plus_hs38d1_analysis_set.fna.gz` | GRCh38 analysis set（PAR 已屏蔽，染色体名 `chrY`） | https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_full_plus_hs38d1_analysis_set.fna.gz |
| `data/source/chrY_callable_regions.20130802.bed` | chrY 可调用区域，GRCh37 坐标（Poznik et al. 2013, *Science* 341:562；Poznik et al. 2016, *Nature Genetics* 沿用） | https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/supporting/chrY/chrY_callable_regions.20130802.bed |
| `data/source/hg19ToHg38.over.chain.gz`、`hg38ToHg19.over.chain.gz` | UCSC liftOver chain | https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz 、https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz |
| `data/source/GRCh37_chrY_PAR.bed.gz`、`GRCh38_chrY_PAR.bed.gz` | chrY PAR（GIAB genome stratifications v3.6；Dwarshuis et al. 2024, *Nature Communications*） | https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh37@all/XY/GRCh37_chrY_PAR.bed.gz 、…/v3.6/GRCh38@all/XY/GRCh38_chrY_PAR.bed.gz |

MD5：`hs37d5.fa.gz` 34096dac17ec49c74f331560a3a15917；`GCA_..._analysis_set.fna.gz` 230f812c7a658ed4a6cbe2c8ad9dc41c；`chrY_callable_regions.20130802.bed` 98d4f1b16c3208fdabc5918a2b699764；`hg19ToHg38.over.chain.gz` 35887f73fe5e2231656504d1f6430900；`hg38ToHg19.over.chain.gz` ff3031d93792f4cbb86af44055efd903；`GRCh37_chrY_PAR.bed.gz` 79ac23a9c139be68ca5002028458a123；`GRCh38_chrY_PAR.bed.gz` 4af9c2db3f32fd22f183f00414a77d60。

另需 Conda 环境提供 `samtools`、`bcftools`、`bedtools`、`parallel` 及 Python（`pysam`、`tomli`）。

## 步骤

### 0-setup

`bash pipe/0-setup.sh`：只使用本地文件，不联网。

1. 检查 `bin/` 中的 GATK 与 JDK。
2. 参考基因组缺少 `.fai`、`.gzi` 或 `.dict` 时补建。
3. 由 `data/source/` 构建 `data/regions/<build>/{accessible,full}.bed`。
4. 将 `liftover_qc.tsv`、`region_summary.tsv` 写入 `output/result/0-setup/`。

#### 区域构建

- **PAR**：GIAB genome stratifications v3.6 的 GRCh37/GRCh38 原生 chrY PAR。
- **full**：参考序列中非 N 区段（`ScatterIntervalsByNs`）− PAR。
- **accessible**：Poznik et al. (2013, *Science*) 的 chrY 可调用区域（1000 Genomes `chrY_callable_regions.20130802.bed`，GRCh37 原生坐标，Poznik et al. 2016 沿用）∩ full。
- **GRCh38 accessible**：沿 UCSC `hg19ToHg38` chain 的 chrY→chrY 无缺口比对块逐块映射。每块须满足：仅由一个比对块覆盖；用 `hg38ToHg19` 反向映射后坐标完全复原；两版本参考序列一致性 ≥ 0.999。成功映射比例低于 0.99 时 setup 失败。

| build | region | intervals | bp |
|---|---|---|---|
| GRCh37 | accessible | 41 | 10,357,187 |
| GRCh37 | full | 11 | 22,884,243 |
| GRCh38 | accessible | 106 | 10,365,818 |
| GRCh38 | full | 50 | 23,636,355 |

Poznik 区域 10,445,993 bp 中有 10,365,818 bp（99.23%）映射到 GRCh38。未映射部分为 chain 缺口 465 bp、反向映射不一致 79,522 bp（集中于 14.0–15.3 Mb 的 4 个区段）、序列不一致 188 bp。

### 1-haplotype-caller

`bash pipe/1-haplotype-caller.sh`

1. `python/check_compat.py` 检查样本表（路径须为绝对路径、`sample_id` 不重复）及 BAM、FASTA、BED 的坐标兼容性：contig 存在、长度一致（及 M5）、BED 位于 contig 内且有序无重叠、每个 BAM 的 `@RG SM` 唯一且等于 `sample_id`。
2. 每个样本在选定区域上运行 `HaplotypeCaller -ploidy 1 -ERC GVCF`，随后在同一并行任务中运行 `ReblockGVCF -ploidy 1 -do-qual-approx`（GnarlyGenotyper 需要 QUALapprox）。只保留 reblock 后的 GVCF。

输出：`output/result/1-haplotype-caller/<build>/<mode>/<sample>.g.vcf.gz(.tbi)`

### 2-joint-genotype

`bash pipe/2-joint-genotype.sh`

1. 样本表：`meta/2-GVCF-path.txt`（`conf` 中 `gvcf_list`），由用户在 1-haplotype-caller 完成后准备，两列 TSV（`sample_id`、GVCF 绝对路径）；示例为本项目 GRCh38/accessible 的 4 个 GVCF。`python/check_compat.py` 逐个检查 GVCF：contig 与参考同名同长、仅含一个样本且等于 `sample_id`、含 `<NON_REF>` 与 `QUALapprox`、已建索引。
2. 区域 BED 由 `SplitIntervals --subdivision-mode INTERVAL_SUBDIVISION` 均衡切为 `shard_count` 片。
3. 每片 `GenomicsDBImport`（`--batch-size`、`--merge-input-intervals`、`--bypass-feature-reader`）→ `GnarlyGenotyper`，片间以 `parallel --bar` 并行；完成后删除该片的 GenomicsDB 工作区。
4. `GatherVcfs` 合并。

输出：`output/result/2-joint-genotype/<build>/<mode>/chrY.joint.vcf.gz(.tbi)`

#### 仅从 GVCF 运行

GVCF 来自其他来源（无 BAM）时，同样只需本步骤：

1. 本目录已含软件、参考基因组与区域 BED（见“本地资源与数据来源”），无需下载。
2. GVCF 须满足：与 `build` 相同的参考版本（GRCh37：hs37d5，`Y`；GRCh38：GRCh38 analysis set，`chrY`）；由 `HaplotypeCaller -ploidy 1 -ERC GVCF` 再经 `ReblockGVCF -ploidy 1 -do-qual-approx` 生成；覆盖所选区域（`full` 的 GVCF 可用于 `accessible`，反之 accessible 以外的区域视为无覆盖）；bgzip 压缩并有 `.tbi`。
3. 按 `meta/2-GVCF-path.txt` 的格式（`sample_id<TAB>GVCF 绝对路径`）写入，在 `conf/2-joint-genotype.toml` 中设置 `build`、`mode`，运行 `bash pipe/2-joint-genotype.sh`。

不满足条件的 GVCF 在分型前即报错退出，并给出原因（如 `no QUALapprox: run ReblockGVCF -do-qual-approx`、`contig chrY absent`）。

## 资源设置

`[runtime]`：`jobs` 为并行样本（步骤 1）或分片（步骤 2）数；`threads` 为每个任务的 PairHMM 线程与 JVM GC 线程；`java_mem` 为每个任务的 Java 堆。`jobs × threads` 不宜超过 CPU 核数，`jobs × java_mem` 不宜超过内存。大队列时 `shard_count` 按约 1 Mb/片 设置（accessible 约 10 片，full 约 24 片），`batch_size` 控制 GenomicsDBImport 同时打开的文件数。

## 验证

数据：GIAB HG002/HG003（AJ 父子）与 HG005/HG006（汉族父子）的 hs37d5 与 GRCh38 比对 BAM，取 chrY 后按读段名哈希以同一种子抽样至约 10×，两版本为同一批读段。基因型比较只计双方 GQ ≥ 20、至少一方为 ALT 的双等位 SNP。

**坐标与分片**（4 组 build × mode 全部满足）：位点有序，无重复位点，无区域外位点，REF 与参考序列一致；各分片区间互不重叠，总长等于区域长度；8 片与 1 片的输出除 `AS_QD` 外逐条一致（GATK 对 QD > 35 以随机抖动重设，分片改变随机序列）。

**基因型一致率**

| 比较 | accessible | full |
|---|---|---|
| 父子（GRCh37 / GRCh38） | 0.990–0.997 / 0.985–0.996 | 0.786–0.805 / 0.721–0.753 |
| 跨家系 | 0.25 | 0.35–0.43 |
| GRCh37 vs GRCh38（同一样本，经 chain 无缺口块映射） | 1.000（每样本 815–1187 位点） | 0.955–0.975 |
| GnarlyGenotyper vs GenotypeGVCFs（同一批 reblock GVCF） | 1.000 | 1.000 |

GenotypeGVCFs 比 GnarlyGenotyper 多出约 3.5%（accessible）和 6–7%（full）的位点，多为单样本、2–3 条读段支持、QUAL 30–50 的变异。其中父子均可判定的位点，父子不一致率为 86%（双方共有位点为 6%），以假阳性为主；父子一致者约占全部父子一致位点的 0.3%。

**运行时间**（4 样本，24 核，单位：秒）

| build | mode | 1-haplotype-caller | 2-joint-genotype |
|---|---|---|---|
| GRCh37 | accessible | 42 | 16 |
| GRCh37 | full | 189 | 17 |
| GRCh38 | accessible | 39 | 20 |
| GRCh38 | full | 218 | 22 |

full 模式的区域为 accessible 的 2.2 倍，HaplotypeCaller 耗时为 4.5–5.6 倍：扩增子与回文区的多拷贝读段使局部组装开销显著增加。4 个样本时联合分型耗时主要来自 JVM 启动，GnarlyGenotyper 的优势随样本数增加而体现；`--bypass-feature-reader` 使 GenomicsDBImport 提速约 16%，输出逐条一致。
