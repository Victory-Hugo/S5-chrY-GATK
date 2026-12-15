#!/usr/bin/env bash
# 用法: source script/load_config.sh <conf.toml>
_cfg_src=$(python "$(dirname "${BASH_SOURCE[0]}")/../python/toml_to_env.py" --config "$1") || return 1
eval "$_cfg_src"
unset _cfg_src
