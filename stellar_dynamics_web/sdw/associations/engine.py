"""Evaluate saved joint MC draws against explicitly approved reference boxes.

The engine performs no catalogue queries, sampling, orbit integration, Gaussian
fitting or physical-profile conversion. Its three-valued decisions preserve the
original sample IDs and requested denominator, including failed/missing draws.
"""
from __future__ import annotations

from collections.abc import Mapping

import numpy as np
import pandas as pd


SIGMA_MULTIPLIER = 3.0
INSIDE, OUTSIDE, UNRESOLVED = np.int8(1), np.int8(0), np.int8(-1)
WARNING_TEXT = (
    "本相容度表示恒星 MC 样本同时落入文献 DTG 各参数中心值 ±3σ 范围的比例。"
    "该范围较宽松，且未考虑参数间的相关性。低相容度提示当前动力学结果与文献团块存在不一致，"
    "建立关联时应谨慎；高相容度也不等于成员概率。请结合观测误差、计算模型及原文信息判断。"
)
SUMMARY_COLUMNS = (
    "group_uid", "group_key", "kind", "paper_id", "group_name", "display_name",
    "substructure", "reference_profile_id", "distance_source", "fields", "n_dimensions",
    "n_reference", "N_requested", "N_hit", "N_fail", "N_unresolved", "N_evaluable",
    "fraction", "fraction_lower_bound", "fraction_upper_bound", "status", "reason",
    "prefilter_rejected", "notes",
)


def _models_list(models):
    if isinstance(models, Mapping):
        if "group_uid" in models or "group_key" in models:
            return [dict(models)]
        return [dict(value, group_uid=value.get("group_uid", key)) for key, value in models.items()]
    return [dict(model) for model in models]


def _fields(model):
    fields = model.get("fields", ())
    if isinstance(fields, str):
        raise ValueError("fields must be a sequence of field names, not text")
    fields = list(fields)
    if not fields or any(not isinstance(field, str) or not field for field in fields):
        raise ValueError("reference model has no valid comparison fields")
    if len(set(fields)) != len(fields):
        raise ValueError("reference model repeats comparison fields")
    return fields


def _vector(model, names, fields):
    value = next((model[name] for name in names if name in model), None)
    if isinstance(value, Mapping):
        return np.asarray([value[field] for field in fields], dtype=float)
    result = np.asarray(value, dtype=float)
    if result.ndim != 1 or len(result) != len(fields):
        raise ValueError(f"{names[0]} must define one value for every comparison field")
    return result


def _approval(model, comparable):
    uid = model.get("group_uid", model.get("group_key"))
    # Approval is deliberately opt-in. The surrounding service must establish
    # potential, observer, units, signs and energy-zero compatibility.
    approval = model.get("compatible", False) if comparable is None else comparable.get(uid, False)
    if isinstance(approval, Mapping):
        decision = approval.get("compatible", approval.get("comparable", False))
        approved = isinstance(decision, (bool, np.bool_)) and bool(decision)
        reason = str(approval.get("reason", ""))
    else:
        approved, reason = approval is True or approval is np.True_, ""
    if not approved and not reason:
        reason = "reference physical profile has not been explicitly matched to these MC features"
    return approved, reason


def _input_mask(frame):
    if "input_valid" not in frame:
        return np.ones(len(frame), dtype=bool)

    def valid(value):
        if isinstance(value, str):
            return value.strip().lower() in ("true", "1")
        if pd.isna(value):
            return False
        return value is True or isinstance(value, (bool, np.bool_, int, np.integer, float, np.floating)) and value == 1

    return frame["input_valid"].map(valid).to_numpy(dtype=bool)


def evaluate_box_models(samples, models, *, comparable=None, prefilter=True,
                        branch="unknown", include_flags=True):
    """Return ``(summary, flags, metadata)`` for fixed inclusive 3-sigma boxes.

    ``models`` is a sequence of dictionaries or a mapping keyed by group UID.
    Required model keys: ``group_uid`` (``group_key`` alias), ``fields``,
    ``center`` (``mu`` alias), ``scale`` (``scales``/``sigma`` aliases).
    Centers/scales may be dictionaries or arrays ordered like ``fields``.

    ``comparable`` maps group UIDs to Python bools or dictionaries containing
    ``compatible`` and ``reason``. If omitted, each model must explicitly carry
    ``compatible=True``. A profile name alone never approves a comparison.

    Fractions are only given as point values when all original draws can be
    evaluated. Otherwise lower/upper bounds bracket unresolved draws. Flags are
    int8: 1=inside every dimension, 0=outside, -1=unresolved. No rows are removed.
    """
    frame = pd.DataFrame(samples)
    if "sample_id" not in frame:
        raise ValueError("联合 MC 样本必须提供 sample_id")
    if frame.sample_id.isna().any() or frame.sample_id.duplicated().any():
        raise ValueError("联合 MC 样本要求唯一且不缺失的 sample_id")
    n = len(frame)
    if not n:
        raise ValueError("没有可供比较的 MC 样本")
    if comparable is not None and not isinstance(comparable, Mapping):
        raise TypeError("comparable must be a group UID mapping")
    model_list = _models_list(models)
    uids = [model.get("group_uid", model.get("group_key")) for model in model_list]
    if any(not isinstance(uid, str) or not uid for uid in uids):
        raise ValueError("每个参考团块必须有非空字符串 group_uid")
    if len(set(uids)) != len(uids):
        raise ValueError("参考团块 group_uid 不能重复")
    inputs_valid = _input_mask(frame)
    column_cache = {}
    # Build all columns together rather than repeatedly inserting hundreds of
    # group columns into a fragmented pandas frame.
    flags = {"sample_id": frame["sample_id"].copy().reset_index(drop=True)}
    rows, reference_boxes = [], {}

    for model, uid in zip(model_list, uids):
        state = np.full(n, UNRESOLVED, dtype=np.int8)
        approved, reason = _approval(model, comparable)
        status = "profile_not_comparable"
        used_prefilter = False
        try:
            fields = _fields(model)
        except (ValueError, TypeError):
            fields = []
        if approved:
            try:
                fields = _fields(model)
                center = _vector(model, ("center", "mu"), fields)
                scale = _vector(model, ("scale", "scales", "sigma"), fields)
                if not np.isfinite(center).all() or not np.isfinite(scale).all() or (scale <= 0).any():
                    raise ValueError("reference centers must be finite and every dispersion must be finite and >0")
                lower, upper = center - SIGMA_MULTIPLIER * scale, center + SIGMA_MULTIPLIER * scale
                if not np.isfinite(lower).all() or not np.isfinite(upper).all():
                    raise ValueError("non-finite reference box boundaries")
                reference_boxes[uid] = {
                    "fields": fields, "center": center.tolist(), "scale": scale.tolist(),
                    "lower": lower.tolist(), "upper": upper.tolist(),
                }
            except (ValueError, KeyError, TypeError, OverflowError) as error:
                status, reason = "invalid_reference_model", str(error)
            else:
                missing = [field for field in fields if field not in frame]
                if missing:
                    status, reason = "missing_comparison_fields", "missing MC fields: " + ", ".join(missing)
                else:
                    for field in fields:
                        if field not in column_cache:
                            column_cache[field] = pd.to_numeric(frame[field], errors="coerce").to_numpy(dtype=float)
                    values = np.column_stack([column_cache[field] for field in fields])
                    valid = inputs_valid & np.isfinite(values).all(axis=1)
                    if valid.any():
                        target = values[valid]
                        # The prefilter uses the FULL target joint-sample extent
                        # and projections of the SAME final inclusive box. It
                        # cannot reject a sample which the full test would hit.
                        disjoint = prefilter and bool(
                            ((target.max(axis=0) < lower) | (target.min(axis=0) > upper)).any()
                        )
                        if disjoint:
                            state[valid] = OUTSIDE
                            used_prefilter = True
                        else:
                            inside = ((target >= lower) & (target <= upper)).all(axis=1)
                            state[valid] = np.where(inside, INSIDE, OUTSIDE).astype(np.int8)
                        status = "complete" if valid.all() else "partial"
                        reason = "" if valid.all() else "some original MC draws have missing/non-finite required fields or invalid saved inputs"
                    else:
                        status, reason = "unresolved", "no joint MC draw has all required finite fields and a valid saved input"

        hit, fail, unknown = (int((state == code).sum()) for code in (INSIDE, OUTSIDE, UNRESOLVED))
        row = dict(
            group_uid=uid, group_key=uid, kind=model.get("kind", "dtg"), paper_id=model.get("paper_id", ""),
            group_name=model.get("group_name", model.get("name", uid)),
            display_name=model.get("display_name", model.get("group_name", model.get("name", uid))),
            substructure=model.get("substructure", ""), reference_profile_id=model.get("reference_profile_id", ""),
            distance_source=branch, fields=", ".join(fields), n_dimensions=len(fields),
            n_reference=model.get("n_reference", model.get("n_members", None)), N_requested=n,
            N_hit=hit, N_fail=fail, N_unresolved=unknown, N_evaluable=hit + fail,
            fraction=hit / n if unknown == 0 else None,
            fraction_lower_bound=hit / n, fraction_upper_bound=(hit + unknown) / n,
            status=status, reason=reason, prefilter_rejected=used_prefilter, notes=model.get("notes", ""),
        )
        rows.append(row)
        if include_flags:
            flags[uid] = state

    metadata = dict(
        method="inclusive_joint_3sigma_box", sigma_multiplier=SIGMA_MULTIPLIER,
        N_requested=n, n_models=len(model_list), distance_source=branch,
        denominator="all saved requested MC rows; no removal or renormalization",
        flag_codes={"inside": 1, "outside": 0, "unresolved": -1},
        interval_meaning="Bounds bracket unresolved MC draws; they are not sampling confidence intervals",
        interpretation="MC reference-box compatibility fraction; not a membership posterior",
        prefilter="full joint-MC bounding-box intersection with projections of the identical final reference box" if prefilter else "disabled",
        n_prefilter_rejected=sum(row["prefilter_rejected"] for row in rows),
        reference_boxes=reference_boxes, warning=WARNING_TEXT,
    )
    return pd.DataFrame(rows, columns=SUMMARY_COLUMNS), pd.DataFrame(flags), metadata
