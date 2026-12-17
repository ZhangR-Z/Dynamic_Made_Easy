"""Explicit, versioned reference-data corrections; never edit acquired tables."""
from __future__ import annotations

import hashlib
import json


def model_sha256(model):
    payload = json.dumps(model, sort_keys=True, ensure_ascii=False,
                         allow_nan=False, separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest()


def apply_model_corrections(models, correction):
    """Apply reviewed replacements only to the exact audited input models.

    Rebuilt catalogues may already contain the corrected values. Unknown input
    revisions fail closed, requiring the correction to be checked again.
    """
    if correction.get("schema_version") != "1.0":
        raise ValueError("Unsupported reference-model correction schema")
    result = list(models)
    indices = {model["group_key"]: i for i, model in enumerate(models)}
    if len(indices) != len(models):
        raise ValueError("Duplicate reference model keys")
    seen = set()
    for entry in correction["replacements"]:
        key, replacement = entry["group_key"], entry["model"]
        if key in seen or key not in indices or replacement["group_key"] != key:
            raise ValueError("Invalid or duplicated reference-model correction")
        seen.add(key)
        current = result[indices[key]]
        if current == replacement:
            continue
        if model_sha256(current) != entry["previous_model_sha256"]:
            raise ValueError(f"Reference model {key} has changed; re-audit its correction")
        result[indices[key]] = replacement
    return result


def apply_group_annotations(groups, models, annotations):
    """Apply published substructure labels to exact catalogue and scheme keys."""
    if annotations.get("schema_version") != "1.0":
        raise ValueError("Unsupported group annotation schema")
    known = set(groups["group_key"])
    labels = {}
    for entry in annotations["entries"]:
        label = entry["substructure"]
        if not isinstance(label, str):
            raise TypeError("Substructure annotations must be strings")
        for key in entry["group_keys"]:
            if key not in known or key in labels:
                raise ValueError(f"Unknown or duplicate annotated group: {key}")
            labels[key] = label
    names = groups["group_key"].map(labels)
    annotated_groups = groups.assign(substructure=groups["substructure"].where(names.isna(), names))
    annotated_models = [
        {**model, "substructure": labels[model["group_key"]]} if model["group_key"] in labels else model
        for model in models
    ]
    return annotated_groups, annotated_models
