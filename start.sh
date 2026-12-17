#!/bin/sh
set -eu
repo_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
python="$repo_dir/.venv/bin/python"
if [ ! -x "$python" ]; then
    printf '%s\n' '请先按 README.md 创建 .venv 并安装依赖。' >&2
    exit 1
fi
exec "$python" -B "$repo_dir/stellar_dynamics_web/launch.py" "$@"
