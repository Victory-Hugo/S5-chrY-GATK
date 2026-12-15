#!/usr/bin/env bash
# 0-setup：GATK + JDK 安装到 bin/，参考基因组下载并建 .fai/.dict
# 用法: bash pipe/0-setup.sh [conf/0-setup.toml]
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
source script/load_config.sh "${1:-conf/0-setup.toml}"
mkdir -p "$PATH_BIN_DIR" "$PATH_REF_DIR" "$PATH_TEMP_DIR"
BIN=$(realpath "$PATH_BIN_DIR")
REF="$PATH_REF_DIR/$(basename "$URL_REFERENCE" .gz)"

# 1. JDK
if [[ ! -x "$BIN/jdk/bin/java" ]]; then
  echo "[1/3] JDK"
  curl -fL --retry 3 -o "$PATH_TEMP_DIR/jdk.tar.gz" "$URL_JDK"
  rm -rf "$PATH_TEMP_DIR/jdk" && mkdir "$PATH_TEMP_DIR/jdk"
  tar -xzf "$PATH_TEMP_DIR/jdk.tar.gz" -C "$PATH_TEMP_DIR/jdk" --strip-components=1
  rm -rf "$BIN/jdk" && mv "$PATH_TEMP_DIR/jdk" "$BIN/jdk"
fi

# 2. GATK
if [[ ! -x "$BIN/gatk/gatk" ]]; then
  echo "[2/3] GATK"
  curl -fL --retry 3 -o "$PATH_TEMP_DIR/gatk.zip" "$URL_GATK"
  rm -rf "$PATH_TEMP_DIR/gatk_unzip" && unzip -q "$PATH_TEMP_DIR/gatk.zip" -d "$PATH_TEMP_DIR/gatk_unzip"
  rm -rf "$BIN/gatk" && mv "$PATH_TEMP_DIR"/gatk_unzip/gatk-* "$BIN/gatk"
fi

# 3. 参考基因组
if [[ ! -s "${REF%.*}.dict" ]]; then
  echo "[3/3] reference"
  curl -fL --retry 3 -o "$PATH_TEMP_DIR/ref.fna.gz" "$URL_REFERENCE"
  gzip -dc "$PATH_TEMP_DIR/ref.fna.gz" > "$PATH_TEMP_DIR/ref.fna"
  "$SOFTWARE_SAMTOOLS" faidx "$PATH_TEMP_DIR/ref.fna"
  "$SOFTWARE_SAMTOOLS" dict -u "file://$(realpath "$PATH_REF_DIR")/$(basename "$REF")" -o "$PATH_TEMP_DIR/ref.dict" "$PATH_TEMP_DIR/ref.fna"
  mv "$PATH_TEMP_DIR/ref.fna" "$REF"; mv "$PATH_TEMP_DIR/ref.fna.fai" "$REF.fai"; mv "$PATH_TEMP_DIR/ref.dict" "${REF%.*}.dict"
fi
rm -rf "$PATH_TEMP_DIR"
PATH="$BIN/jdk/bin:$PATH" "$BIN/gatk/gatk" --version
