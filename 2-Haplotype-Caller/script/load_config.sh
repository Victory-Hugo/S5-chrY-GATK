#!/usr/bin/env bash
# 用法: source script/load_config.sh <conf.toml> [section ...]
_cfg_args=(--config "$1"); (( $# > 1 )) && _cfg_args+=(--sections "${@:2}")
_cfg_src=$(python "$(dirname "${BASH_SOURCE[0]}")/../python/toml_to_env.py" "${_cfg_args[@]}") || return 1
eval "$_cfg_src"
unset _cfg_src _cfg_args
