#!/usr/bin/env bash
# 1-sex-check：samtools idxstats 判定性别 → 提取男性 chrY BAM
# 用法: bash pipe/1-sex-check.sh [conf/1-sex-check.toml]
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
source script/load_config.sh "${1:-conf/1-sex-check.toml}"

IDX_DIR="$PATH_TEMP_DIR/idxstats"
BAM_TMP="$PATH_TEMP_DIR/chrY_bam"
BAM_OUT="$PATH_RESULT_DIR/chrY_bam"
QC_TSV="sex_qc.tsv"
mkdir -p "$IDX_DIR" "$BAM_TMP" "$BAM_OUT"

# 1. idxstats
echo "[1/3] samtools idxstats"
"$SOFTWARE_PARALLEL" --bar --halt now,fail=1 -j "$RUNTIME_JOBS" --colsep '\t' \
  "$SOFTWARE_SAMTOOLS" idxstats {2} '>' "$IDX_DIR/{1}.idxstats.tsv" :::: "$PATH_BAM_LIST"

# 2. 性别判定
echo "[2/3] sex inference"
"$SOFTWARE_PYTHON" "$PATH_SEX_MODULE" \
  --idxstats-dir "$IDX_DIR" --bam-list "$PATH_BAM_LIST" --output "$PATH_TEMP_DIR/$QC_TSV" \
  --x-regex "$PARAM_X_REGEX" --y-regex "$PARAM_Y_REGEX" --autosome-regex "$PARAM_AUTOSOME_REGEX" \
  --male-min-y "$PARAM_MALE_MIN_Y" --female-max-y "$PARAM_FEMALE_MAX_Y"
mv "$PATH_TEMP_DIR/$QC_TSV" "$PATH_RESULT_DIR/$QC_TSV"

# 3. 提取男性 chrY，补 @RG（ID/SM=sample_id）并坐标排序
echo "[3/3] extract chrY BAM (male)"
MALES="$PATH_TEMP_DIR/male.tsv"
awk -F'\t' 'NR>1 && $10=="male"{print $1"\t"$2"\t"$3}' "$PATH_RESULT_DIR/$QC_TSV" > "$MALES"
# 删除不再判定为男性的旧输出
for f in "$BAM_OUT"/*.chrY.bam; do
  [[ -e "$f" ]] || continue
  s=$(basename "$f" .chrY.bam)
  cut -f1 "$MALES" | grep -qxF "$s" || rm -f "$f" "$f.bai"
done
if [[ "$RUNTIME_OVERWRITE" != true ]]; then
  while IFS=$'\t' read -r s b y; do
    [[ -s "$BAM_OUT/$s.chrY.bam.bai" ]] || printf '%s\t%s\t%s\n' "$s" "$b" "$y"
  done < "$MALES" > "$MALES.todo"
  mv "$MALES.todo" "$MALES"
fi
if [[ -s "$MALES" ]]; then
  "$SOFTWARE_PARALLEL" --bar --halt now,fail=1 -j "$RUNTIME_JOBS" --colsep '\t' \
    "$SOFTWARE_SAMTOOLS" view -@ "$RUNTIME_THREADS" -u {2} {3} \
    '|' "$SOFTWARE_SAMTOOLS" addreplacerg -m overwrite_all -r "'ID:{1}'" -r "'SM:{1}'" -r "'PL:$PARAM_RG_PLATFORM'" -u - \
    '|' "$SOFTWARE_SAMTOOLS" sort -@ "$RUNTIME_THREADS" -o "$BAM_TMP/{1}.chrY.bam" - \
    '&&' "$SOFTWARE_SAMTOOLS" index "$BAM_TMP/{1}.chrY.bam" \
    '&&' mv "$BAM_TMP/{1}.chrY.bam" "$BAM_TMP/{1}.chrY.bam.bai" "$BAM_OUT/" :::: "$MALES"
fi
echo "[DONE] $(cut -f10 "$PATH_RESULT_DIR/$QC_TSV" | tail -n +2 | sort | uniq -c | xargs)"
