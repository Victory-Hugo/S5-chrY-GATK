#!/usr/bin/env bash
# 由 PARAM_BUILD（GRCh37|GRCh38）与 PARAM_MODE（accessible|full）或 PARAM_CUSTOM_BED 确定：
#   REF  REF_DICT  CONTIG  REGION_BED  REGION_TAG（<build>/<mode|custom-名称>）
# 前置: 已加载 conf/0-setup.toml 的 grch37/grch38 段与步骤 conf
_b=${PARAM_BUILD^^}
[[ $_b == GRCH37 || $_b == GRCH38 ]] || { echo "[ERROR] build must be GRCh37 or GRCh38: $PARAM_BUILD" >&2; return 1; }
_v="${_b}_REFERENCE"; REF=${!_v}
REF_DICT="${REF%.gz}"; REF_DICT="${REF_DICT%.*}.dict"
_v="${_b}_CONTIG"; CONTIG=${!_v}
_v="${_b}_REGION_DIR"; _rd=${!_v}
if [[ -n "${PARAM_CUSTOM_BED:-}" ]]; then
  REGION_BED=$PARAM_CUSTOM_BED
  REGION_TAG="$PARAM_BUILD/custom-$(basename "${PARAM_CUSTOM_BED%.bed}")"
else
  [[ $PARAM_MODE == accessible || $PARAM_MODE == full ]] || { echo "[ERROR] mode must be accessible or full: $PARAM_MODE" >&2; return 1; }
  REGION_BED="$_rd/$PARAM_MODE.bed"
  REGION_TAG="$PARAM_BUILD/$PARAM_MODE"
fi
[[ -s "$REF.fai" && -s "$REF_DICT" && -s "$REGION_BED" ]] || { echo "[ERROR] reference or region BED missing; run pipe/0-setup.sh" >&2; return 1; }
unset _b _v _rd
