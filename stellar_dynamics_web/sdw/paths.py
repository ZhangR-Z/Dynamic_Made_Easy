import os
import sys
from pathlib import Path

APP = Path(__file__).resolve().parents[1]
PROJECT = APP.parent
RUNTIME = APP / "runtime"
RUNS = APP / "runs"
for _name in ("cache", "logs", "tmp", "matplotlib", "astropy", "xdg", "uploads"):
    (RUNTIME / _name).mkdir(parents=True, exist_ok=True)
RUNS.mkdir(exist_ok=True)
sys.dont_write_bytecode = True
for _key, _value in {
    "PYTHONDONTWRITEBYTECODE": "1", "MPLCONFIGDIR": str(RUNTIME / "matplotlib"),
    "XDG_CACHE_HOME": str(RUNTIME / "xdg"), "XDG_CONFIG_HOME": str(RUNTIME / "xdg"),
    "TMPDIR": str(RUNTIME / "tmp"), "ASTROPY_CACHE_DIR": str(RUNTIME / "astropy"),
    "ASTROPY_CONFIG_DIR": str(RUNTIME / "astropy"), "NUMBA_CACHE_DIR": str(RUNTIME / "cache"),
    "STREAMLIT_BROWSER_GATHER_USAGE_STATS": "false",
}.items():
    os.environ[_key] = _value


def inside_app(path):
    path = Path(path).resolve()
    if APP not in path.parents:
        raise ValueError("所有写入路径必须在 stellar_dynamics_web 内")
    return path
