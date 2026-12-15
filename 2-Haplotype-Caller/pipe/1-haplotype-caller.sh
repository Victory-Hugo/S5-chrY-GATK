#!/usr/bin/env bash
# 1-haplotype-caller：每个 chrY BAM 在选定区域上 HaplotypeCaller -ERC GVCF → ReblockGVCF（-do-qual-approx，供 GnarlyGenotyper）
# 只保留 reblock 后的 GVCF。用法: bash pipe/1-haplotype-caller.sh [conf/1-haplotype-caller.toml]
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
CONF="${1:-conf/1-haplotype-caller.toml}"
source script/load_config.sh "$CONF" path
source script/load_config.sh "$PATH_SETUP_CONF" grch37 grch38
source script/load_config.sh "$CONF"
source script/select_region.sh
export JAVA_HOME=$(realpath "$SOFTWARE_JAVA_HOME")
export PATH="$JAVA_HOME/bin:$PATH"
GATK=$(realpath "$SOFTWARE_GATK")
JOPT="-Xmx$RUNTIME_JAVA_MEM -XX:+UseParallelGC -XX:ParallelGCThreads=$RUNTIME_THREADS"
T="$PATH_TEMP_DIR/$REGION_TAG"
OUT="$PATH_RESULT_DIR/$REGION_TAG"
mkdir -p "$T" "$OUT"
echo "[region] $REGION_TAG: $REGION_BED ($(awk '{l+=$3-$2} END{print l}' "$REGION_BED") bp)"

# 1. 坐标兼容性：BAM / FASTA / BED
"$SOFTWARE_PYTHON" "$SOFTWARE_COMPAT_MODULE" --reference "$REF" --contig "$CONTIG" --region-bed "$REGION_BED" \
  --bam-list "$PATH_BAM_LIST" --output "$T/compat.tsv" 2> "$T/compat.log" \
  || { cat "$T/compat.log" >&2; exit 1; }

# 2. 待处理样本；删除不在样本表中的旧输出
TODO="$T/todo.tsv"
cut -f1 "$PATH_BAM_LIST" > "$T/samples.txt"
for f in "$OUT"/*.g.vcf.gz; do
  [[ -e "$f" ]] || continue
  grep -qxF "$(basename "$f" .g.vcf.gz)" "$T/samples.txt" || rm -f "$f" "$f.tbi"
done
while IFS=$'\t' read -r s b; do
  [[ -n "$s" ]] || continue
  [[ "$RUNTIME_OVERWRITE" != true && -s "$OUT/$s.g.vcf.gz.tbi" ]] || printf '%s\t%s\n' "$s" "$b"
done < "$PATH_BAM_LIST" > "$TODO"

# 3. HaplotypeCaller → ReblockGVCF
echo "[HaplotypeCaller + ReblockGVCF] $(wc -l < "$TODO") sample(s)"
if [[ -s "$TODO" ]]; then
  "$SOFTWARE_PARALLEL" --bar --halt now,fail=1 -j "$RUNTIME_JOBS" --colsep '\t' \
    "$GATK" --java-options "'$JOPT'" HaplotypeCaller \
      -R "$REF" -I {2} -L "$REGION_BED" -ploidy "$PARAM_PLOIDY" -ERC GVCF \
      --native-pair-hmm-threads "$RUNTIME_THREADS" -O "$T/{1}.raw.g.vcf.gz" \
      '>' "$T/{1}.log" '2>&1' \
    '&&' "$GATK" --java-options "'$JOPT'" ReblockGVCF \
      -R "$REF" -ploidy "$PARAM_PLOIDY" -do-qual-approx \
      -V "$T/{1}.raw.g.vcf.gz" -O "$T/{1}.g.vcf.gz" \
      '>>' "$T/{1}.log" '2>&1' \
    '&&' rm -f "$T/{1}.raw.g.vcf.gz" "$T/{1}.raw.g.vcf.gz.tbi" \
    '&&' mv -f "$T/{1}.g.vcf.gz" "$T/{1}.g.vcf.gz.tbi" "$OUT/" :::: "$TODO"
fi
echo "[DONE] $(ls "$OUT"/*.g.vcf.gz | wc -l) GVCF in $OUT"
