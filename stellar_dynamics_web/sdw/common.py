from .paths import APP, PROJECT
import hashlib
import json
import math
import re
from datetime import datetime, timezone
from pathlib import Path
from pandas import NA, NaT

_LEGACY_ERROR_SIDE = re.compile(r"((?:^|_)(?:error|err))_(lo|hi)(?=_|$)")


def normalize_asymmetric_errors(value):
    """Translate legacy error names in derived JSON data, preserving raw rows."""
    if isinstance(value, dict):
        updated = {}
        changed = False
        for key, item in value.items():
            name = (
                _LEGACY_ERROR_SIDE.sub(lambda m: m[1] + ("_minus" if m[2] == "lo" else "_plus"), key)
                if isinstance(key, str) else key
            )
            if name != key and name in value:
                changed = True
                continue
            normalized = item if key == "raw" else normalize_asymmetric_errors(item)
            updated[name] = normalized
            changed = changed or (name != key or normalized is not item)
        return updated if changed else value
    if isinstance(value, list):
        items = [normalize_asymmetric_errors(item) for item in value]
        return value if all(new is old for new, old in zip(items, value)) else items
    return value


def utcnow():
    return datetime.now(timezone.utc).isoformat()


def number(value, default=None):
    try:
        n = float(value)
        return n if math.isfinite(n) else default
    except (ValueError, TypeError):
        return default


def source_id(value):
    # Reject floats even when they happen to be exactly representable.
    if not isinstance(value, str) or not re.fullmatch(r"[0-9]{1,19}", value.strip()):
        raise ValueError("Gaia source ID 必须是十进制数字字符串，不能使用浮点数或科学计数法")
    value = value.strip()
    if not 0 < int(value) <= 9223372036854775807:
        raise ValueError("source ID 超出有符号 64 位正整数范围")
    return value


def clean(value):
    if value is NA or value is NaT:
        return None
    if isinstance(value, dict):
        return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(x) for x in value]
    if hasattr(value, "tolist"):
        return clean(value.tolist())
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def dumps(value):
    return json.dumps(clean(value), ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)


def fingerprint(value):
    return hashlib.sha256(dumps(value).encode()).hexdigest()


def write_json(path, value):
    from .paths import inside_app
    path = inside_app(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(dumps(value), encoding="utf-8")
    tmp.replace(path)


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def original_hashes():
    names = read_json(APP / "original_files.sha256.json")
    return {name: hashlib.sha256((PROJECT / name).read_bytes()).hexdigest() for name in names}


def verify_originals():
    baseline = read_json(APP / "original_files.sha256.json")
    changed = [name for name, digest in baseline.items()
               if not (PROJECT / name).is_file() or hashlib.sha256((PROJECT / name).read_bytes()).hexdigest() != digest]
    # Finder may update .DS_Store while the project folder is open. Do not write
    # or "restore" this existing file; report it explicitly, separately from
    # protected source/configuration/scientific data.
    os_metadata=[name for name in changed if Path(name).name==".DS_Store"]
    protected_changed=[name for name in changed if name not in os_metadata]
    return {"checked":len(baseline),"changed":changed,"protected_changed":protected_changed,
            "os_metadata_changed":os_metadata,"all_files_identical":not changed,"ok":not protected_changed}
