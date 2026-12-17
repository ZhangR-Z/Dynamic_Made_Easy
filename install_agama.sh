#!/bin/sh
set -eu

repo_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
python="$repo_dir/.venv/bin/python"
if [ ! -x "$python" ]; then
    printf '%s\n' '请先按 README.md 创建 .venv 并安装 requirements.txt。' >&2
    exit 1
fi
"$python" -B -c 'import numpy, setuptools, wheel'

gsl_prefix=${DME_GSL_PREFIX:-}
if [ -z "$gsl_prefix" ] && command -v gsl-config >/dev/null 2>&1; then
    gsl_prefix=$(gsl-config --prefix)
fi
if [ -z "$gsl_prefix" ] || [ ! -r "$gsl_prefix/include/gsl/gsl_version.h" ]; then
    printf '%s\n' '找不到 GSL 开发文件。请按 README.md 安装 GSL 或设置 DME_GSL_PREFIX。' >&2
    exit 1
fi

commit=f302756b8af2b763db58e278e30478517dc8eea3
expected_sha256=3c6c062aeae5de2fe707e3a389ed5733b67229f3494f6e058338565ff6868910
mkdir -p "$repo_dir/runtime"
build_dir=$(mktemp -d "$repo_dir/runtime/agama.XXXXXX")
archive="$build_dir/agama.tar.gz"
curl --fail --location --retry 2 --output "$archive" \
    "https://codeload.github.com/GalacticDynamics-Oxford/Agama/tar.gz/$commit"
"$python" -B -c 'import hashlib, pathlib, sys
if hashlib.sha256(pathlib.Path(sys.argv[1]).read_bytes()).hexdigest() != sys.argv[2]:
    raise SystemExit("Agama 源码包的 SHA-256 不匹配")
' "$archive" "$expected_sha256"
tar -xzf "$archive" -C "$build_dir"
cd "$build_dir/Agama-$commit"

# Preinstalled GSL supplies the required headers. Serial make avoids an
# upstream symlink race. Leave optional feature prompts to the installer.
env CFLAGS="${CFLAGS:+$CFLAGS }-I$gsl_prefix/include" \
    LDFLAGS="${LDFLAGS:+$LDFLAGS }-L$gsl_prefix/lib" MAKEFLAGS=-j1 \
    "$python" -B setup.py bdist_wheel --dist-dir "$build_dir/wheels"
cd "$repo_dir"
"$python" -B -m pip install --no-deps "$build_dir"/wheels/*.whl
"$python" -B -c 'import agama; print("Agama 已就绪", agama.__version__)'
