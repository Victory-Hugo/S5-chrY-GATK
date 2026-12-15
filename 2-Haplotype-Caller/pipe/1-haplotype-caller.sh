#!/usr/bin/env bash
# 1-haplotype-caller：GATK HaplotypeCaller -ERC GVCF，每个 chrY BAM 输出一个 GVCF
# 用法: bash pipe/1-haplotype-caller.sh [conf/1-haplotype-caller.toml]
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
source script/load_config.sh "${1:-conf/1-haplotype-caller.toml}"
export JAVA_HOME=$(realpath "$SOFTWARE_JAVA_HOME")
export PATH="$JAVA_HOME/bin:$PATH"
GATK=$(realpath "$SOFTWARE_GATK")

TODO="$PATH_TEMP_DIR/todo.tsv"
mkdir -p "$PATH_TEMP_DIR" "$PATH_RESULT_DIR"
[[ -s "$PATH_REFERENCE.fai" && -s "${PATH_REFERENCE%.*}.dict" ]] || { echo "[ERROR] reference index missing; run pipe/0-setup.sh" >&2; exit 1; }

# 1. 待处理样本；删除不在样本表中的旧输出
cut -f1 "$PATH_BAM_LIST" > "$PATH_TEMP_DIR/samples.txt"
for f in "$PATH_RESULT_DIR"/*.g.vcf.gz; do
  [[ -e "$f" ]] || continue
  grep -qxF "$(basename "$f" .g.vcf.gz)" "$PATH_TEMP_DIR/samples.txt" || rm -f "$f" "$f.tbi"
done
while IFS=$'\t' read -r s b; do
  [[ -n "$s" ]] || continue
  [[ -s "$b" && -s "$b.bai" ]] || { echo "[ERROR] $s: BAM/BAI not found: $b" >&2; exit 1; }
  [[ "$RUNTIME_OVERWRITE" != true && -s "$PATH_RESULT_DIR/$s.g.vcf.gz.tbi" ]] || printf '%s\t%s\n' "$s" "$b"
done < "$PATH_BAM_LIST" > "$TODO"

# 2. HaplotypeCaller
echo "[HaplotypeCaller] $(wc -l < "$TODO") sample(s)"
if [[ -s "$TODO" ]]; then
  "$SOFTWARE_PARALLEL" --bar --halt now,fail=1 -j "$RUNTIME_JOBS" --colsep '\t' \
    "$GATK" --java-options "'-Xmx$RUNTIME_JAVA_MEM'" HaplotypeCaller \
      -R "$PATH_REFERENCE" -I {2} -L "$PARAM_INTERVAL" -ploidy "$PARAM_PLOIDY" -ERC GVCF \
      --native-pair-hmm-threads "$RUNTIME_THREADS" -O "$PATH_TEMP_DIR/{1}.g.vcf.gz" \
      '>' "$PATH_TEMP_DIR/{1}.log" '2>&1' \
    '&&' mv "$PATH_TEMP_DIR/{1}.g.vcf.gz" "$PATH_TEMP_DIR/{1}.g.vcf.gz.tbi" "$PATH_RESULT_DIR/" :::: "$TODO"
fi
echo "[DONE] $(ls "$PATH_RESULT_DIR"/*.g.vcf.gz | wc -l) GVCF in $PATH_RESULT_DIR"
