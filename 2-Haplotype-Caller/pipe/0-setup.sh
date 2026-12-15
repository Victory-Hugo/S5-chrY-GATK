#!/usr/bin/env bash
# 0-setup：GATK + JDK 安装到 bin/；GRCh37/GRCh38 参考基因组（.fai/.dict）；chrY 区域
#   full.bed       = 参考中非 N 区段 − PAR
#   accessible.bed = Poznik et al. (2013) 可调用区域 ∩ full（GRCh38 沿 chain 无缺口块映射，经往返与序列一致性检验）
# 用法: bash pipe/0-setup.sh [conf/0-setup.toml]
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
source script/load_config.sh "${1:-conf/0-setup.toml}"
cfg() { local v="${1^^}_${2^^}"; printf '%s' "${!v}"; }

T="$PATH_TEMP_DIR"
mkdir -p "$PATH_BIN_DIR" "$T" "$PATH_RESULT_DIR"
BIN=$(realpath "$PATH_BIN_DIR")
# 断点续传，网络中断后重试
fetch() {
  local i
  for i in $(seq 1 20); do
    curl -fsSL --retry 5 --retry-delay 10 -C - -o "$2" "$1" && return 0
    sleep $((i * 5))
  done
  echo "[ERROR] download failed: $1" >&2; return 1
}

# 1. JDK + GATK
if [[ ! -x "$BIN/jdk/bin/java" ]]; then
  echo "[setup] JDK"
  fetch "$URL_JDK" "$T/jdk.tar.gz"
  mkdir -p "$T/jdk" && tar -xzf "$T/jdk.tar.gz" -C "$T/jdk" --strip-components=1
  mv "$T/jdk" "$BIN/jdk"
fi
if [[ ! -x "$BIN/gatk/gatk" ]]; then
  echo "[setup] GATK"
  fetch "$URL_GATK" "$T/gatk.zip"
  unzip -qo "$T/gatk.zip" -d "$T/gatk_unzip" && mv "$T"/gatk_unzip/gatk-* "$BIN/gatk"
fi
export JAVA_HOME="$BIN/jdk" PATH="$BIN/jdk/bin:$PATH"
GATK="$BIN/gatk/gatk"

# 2. 参考基因组
#    bgzip 压缩（.gz + .fai + .gzi），字典为去掉 .fa.gz 后的 .dict（GATK 默认命名）
for b in grch37 grch38; do
  ref=$(cfg $b reference); dict="${ref%.gz}"; dict="${dict%.*}.dict"
  [[ -s "$dict" && -s "$ref.fai" && -s "$ref.gzi" ]] && continue
  echo "[setup] reference $b"
  mkdir -p "$(dirname "$ref")"
  fetch "$(cfg $b reference_url)" "$T/$b.download.gz"
  gzip -dc "$T/$b.download.gz" | "$SOFTWARE_BGZIP" -@ "$RUNTIME_THREADS" -c > "$T/$b.fa.gz"
  mv "$T/$b.fa.gz" "$ref"
  "$SOFTWARE_SAMTOOLS" faidx "$ref"
  "$SOFTWARE_SAMTOOLS" dict -u "file://$(realpath "$ref")" -o "$dict" "$ref"
done

# 3. full.bed：非 N 区段 − PAR
fetch "$URL_POZNIK_BED" "$T/poznik.bed"
for b in grch37 grch38; do
  ref=$(cfg $b reference); c=$(cfg $b contig); rd=$(cfg $b region_dir)
  mkdir -p "$rd"
  echo "[setup] regions $b"
  "$GATK" ScatterIntervalsByNs -R "$ref" -OT ACGT -O "$T/$b.acgt.interval_list" > "$T/$b.acgt.log" 2>&1
  awk -F'\t' -v c="$c" '$1 == c {print $1"\t"$2-1"\t"$3}' "$T/$b.acgt.interval_list" > "$T/$b.acgt.bed"
  fetch "$(cfg $b par_url)" "$T/$b.par.bed.gz"
  gzip -dc "$T/$b.par.bed.gz" | awk -F'\t' -v c="$c" 'BEGIN{OFS="\t"} $1 ~ /^(chr)?Y$/ {$1=c; print $1,$2,$3}' \
    | sort -k2,2n > "$T/$b.par.bed"
  "$SOFTWARE_BEDTOOLS" subtract -a "$T/$b.acgt.bed" -b "$T/$b.par.bed" > "$rd/full.bed"
done

# 4. accessible.bed
#    GRCh37：Poznik 原生坐标（hg19 与 b37 的 chrY 序列相同，仅命名不同）
R37=$(cfg grch37 reference); C37=$(cfg grch37 contig); RD37=$(cfg grch37 region_dir)
R38=$(cfg grch38 reference); C38=$(cfg grch38 contig); RD38=$(cfg grch38 region_dir)
awk -F'\t' -v c="$C37" 'BEGIN{OFS="\t"} $1 ~ /^(chr)?Y$/ {printf "%s\t%s\t%s\tpoznik_%03d\n", c, $2, $3, ++n}' \
  "$T/poznik.bed" > "$T/poznik.grch37.bed"
"$SOFTWARE_BEDTOOLS" intersect -a "$T/poznik.grch37.bed" -b "$RD37/full.bed" | cut -f1-3 > "$RD37/accessible.bed"

#    GRCh38：沿 UCSC chain（chrY→chrY）的无缺口比对块逐块映射；每块须往返一致且序列一致
fetch "$URL_CHAIN_37_38" "$T/chain_37_38.gz"; fetch "$URL_CHAIN_38_37" "$T/chain_38_37.gz"
gzip -dc "$T/chain_37_38.gz" > "$T/chain_37_38.chain"; gzip -dc "$T/chain_38_37.gz" > "$T/chain_38_37.chain"
"$SOFTWARE_PYTHON" "$SOFTWARE_LIFTOVER_MODULE" --source "$T/poznik.grch37.bed" \
  --chain "$T/chain_37_38.chain" --reverse-chain "$T/chain_38_37.chain" --chain-contig chrY \
  --source-ref "$R37" --source-contig "$C37" --target-ref "$R38" --target-contig "$C38" \
  --min-identity "$PARAM_LIFTOVER_MIN_IDENTITY" --min-lifted-fraction "$PARAM_LIFTOVER_MIN_FRACTION" \
  --output-bed "$T/lifted.bed" --output-qc "$T/liftover_qc.tsv" 2> "$T/liftover.log" \
  || { cat "$T/liftover.log" >&2; exit 1; }
"$SOFTWARE_BEDTOOLS" intersect -a "$T/lifted.bed" -b "$RD38/full.bed" > "$RD38/accessible.bed"
mv -f "$T/liftover_qc.tsv" "$PATH_RESULT_DIR/liftover_qc.tsv"

# 5. 区域汇总
{ printf 'build\tregion\tintervals\tbp\n'
  for b in grch37 grch38; do for m in accessible full; do
    awk -v b="$b" -v m="$m" '{n++; l+=$3-$2} END{printf "%s\t%s\t%d\t%d\n", b, m, n, l}' "$(cfg $b region_dir)/$m.bed"
  done; done; } > "$PATH_RESULT_DIR/region_summary.tsv"
cat "$PATH_RESULT_DIR/region_summary.tsv"
"$GATK" --version 2>/dev/null | grep -m1 'GATK'
