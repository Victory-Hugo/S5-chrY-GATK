#!/usr/bin/env bash
# 2-joint-genotype：区域 BED 均衡分片；每片 GenomicsDBImport → GnarlyGenotyper；GatherVcfs 合并
# 用法: bash pipe/2-joint-genotype.sh [conf/2-joint-genotype.toml]
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
CONF="${1:-conf/2-joint-genotype.toml}"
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
GVCF_DIR="$PATH_GVCF_ROOT/$REGION_TAG"
SHARD_DIR="$T/shards"
MAP="$T/sample_map.tsv"
mkdir -p "$T" "$OUT"
rm -rf "$SHARD_DIR" && mkdir -p "$SHARD_DIR"

# 1. 样本表
cut -f1 "$PATH_BAM_LIST" | sed '/^$/d' | while read -r s; do
  [[ -s "$GVCF_DIR/$s.g.vcf.gz.tbi" ]] || { echo "[ERROR] $s: GVCF not found in $GVCF_DIR" >&2; exit 1; }
  printf '%s\t%s\n' "$s" "$(realpath "$GVCF_DIR/$s.g.vcf.gz")"
done > "$MAP"

# 2. 分片
echo "[1/3] $REGION_TAG: $(wc -l < "$MAP") sample(s), $PARAM_SHARD_COUNT shard(s)"
"$GATK" --java-options "$JOPT" BedToIntervalList -I "$REGION_BED" -SD "${REF%.*}.dict" \
  -O "$T/region.interval_list" > "$T/intervals.log" 2>&1
"$GATK" --java-options "$JOPT" SplitIntervals -R "$REF" -L "$T/region.interval_list" \
  --scatter-count "$PARAM_SHARD_COUNT" --subdivision-mode INTERVAL_SUBDIVISION \
  -O "$SHARD_DIR" >> "$T/intervals.log" 2>&1
ls "$SHARD_DIR"/*-scattered.interval_list | xargs -n1 basename | sed 's/-scattered.interval_list//' > "$T/shards.txt"

# 3. 每片 GenomicsDBImport → GnarlyGenotyper
echo "[2/3] GenomicsDBImport + GnarlyGenotyper"
"$SOFTWARE_PARALLEL" --bar --halt now,fail=1 -j "$RUNTIME_JOBS" \
  "$GATK" --java-options "'$JOPT'" GenomicsDBImport -L "$SHARD_DIR/{}-scattered.interval_list" \
    --sample-name-map "$MAP" --batch-size "$PARAM_BATCH_SIZE" --merge-input-intervals --bypass-feature-reader \
    --genomicsdb-workspace-path "$SHARD_DIR/{}.gdb" '>' "$SHARD_DIR/{}.log" '2>&1' \
  '&&' "$GATK" --java-options "'$JOPT'" GnarlyGenotyper -R "$REF" \
    -L "$SHARD_DIR/{}-scattered.interval_list" -V "gendb://$SHARD_DIR/{}.gdb" \
    -O "$SHARD_DIR/{}.vcf.gz" '>>' "$SHARD_DIR/{}.log" '2>&1' \
  '&&' rm -rf "$SHARD_DIR/{}.gdb" :::: "$T/shards.txt"

# 4. 合并
echo "[3/3] GatherVcfs"
"$GATK" --java-options "$JOPT" GatherVcfs $(sed "s#.*#-I $SHARD_DIR/&.vcf.gz#" "$T/shards.txt") \
  -O "$T/$PARAM_OUTPUT" > "$T/gather.log" 2>&1
"$GATK" IndexFeatureFile -I "$T/$PARAM_OUTPUT" >> "$T/gather.log" 2>&1
mv -f "$T/$PARAM_OUTPUT" "$T/$PARAM_OUTPUT.tbi" "$OUT/"
echo "[DONE] $OUT/$PARAM_OUTPUT"
