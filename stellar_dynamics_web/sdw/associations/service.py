"""Literature identity lookup and explicit, reusable MC reference comparisons.

No observation sampling or orbit integration is performed here. Scientific
libraries are imported only on the explicit compatibility action.
"""
from __future__ import annotations

import hashlib
from pathlib import Path
from functools import lru_cache
import threading

import numpy as np
import pandas as pd

from ..common import fingerprint, source_id, utcnow, write_json, read_json
from ..paths import inside_app
from .catalogue import load_catalogue, lookup_members


VERSION = "literature-box-1"
_SCIENCE_LOCK = threading.RLock()
OBSERVATIONS = ("ra", "dec", "distance", "pmra", "pmdec", "rv")
READY_SOLAR = {
    "shank_mw2017_8249": dict(R0=8.249, z0=0., U=11.1, V=250.7, W=7.25),
    "zhang2024_mcmillan17": dict(R0=8.21, z0=.0208, U=11.1, V=245.34, W=7.25),
}


def _version(catalogue):
    return str(catalogue.get("content_version") or fingerprint(dict(
        manifest=catalogue.get("manifest", {}), models=catalogue.get("models", []),
        profiles=catalogue.get("profiles", {}))))


def catalogue_status():
    cat = load_catalogue()
    manifest = cat.get("manifest", {})
    groups = cat.get("groups", pd.DataFrame())
    coverage = manifest.get("coverage_catalogues", manifest.get("coverage", {}))
    if not coverage:
        coverage = {"dtg": int((groups.get("kind", pd.Series(dtype=str)) == "dtg").sum()),
                    "stream": int((groups.get("kind", pd.Series(dtype=str)) == "stream").sum())}
    notes = manifest.get("notes", manifest.get("limitations", []))
    figure = manifest.get("dodd2023_figure2")
    if figure:
        notes = [notes] if isinstance(notes, str) else list(notes or ())
        notes.append(f"{figure['note']} [论文图 2]({figure['source_url']})")
    return dict(version=_version(cat), coverage=coverage, kind_counts=groups.kind.value_counts().to_dict() if 'kind' in groups else manifest.get("kind_counts", {}),
                notes=notes)


def membership_query_signature(target, radius=2.):
    target=target or {}
    return fingerprint(dict(source_id=target.get("source_id"), release=target.get("release"),
        coordinate_radius_arcsec=radius,
        coordinates={k:target.get(k) for k in ('ra','dec','pmra','pmdec','ref_epoch')} if target else {}))


def current_membership_matches(query, target, *, catalogue_version=None):
    """Only link evidence queried for this exact target and catalogue snapshot."""
    if not query:return None
    radius=query.get('payload',{}).get('metadata',{}).get('coordinate_radius_arcsec',2.)
    if query.get('target_signature')!=membership_query_signature(target,radius):return None
    version=catalogue_version if catalogue_version is not None else _version(load_catalogue())
    if query.get('catalogue_version')!=version:return None
    return query['payload'].get('matches')


def _reliable_unique(rows, key):
    if len(rows) != 1 or not rows[0].get(key):
        return None
    flag = rows[0].get("probable_match")
    if flag is not None and str(flag).lower() not in ("true", "1", "t"):
        return None
    return source_id(str(rows[0][key]))


def query_memberships(target, *, client=None, coordinate_radius_arcsec=2.):
    """Return every literature classification; failures preserve other matches."""
    if not isinstance(target.get("source_id"), str):
        raise ValueError("Gaia source ID 必须是精确字符串")
    sid = source_id(target["source_id"])
    release = target["release"]
    if release not in ("DR3", "DR4"):
        raise ValueError("目标发布版本仅支持 DR3 / DR4")
    from ..catalogs import TapClient, dr3_links
    cat = load_catalogue()
    notes, links, matches = [], [], []
    identities={}

    def collect(value, version, method):
        from .catalogue import identifier_family
        identities[identifier_family(version)]=value
        frame = lookup_members(value, release=version, catalogue=cat)
        if not frame.empty:
            frame = frame.copy()
            original = frame.get("identity_method", pd.Series("author_original_identifier", index=frame.index))
            verified = original.eq("verified_gaia_identity_enrichment")
            derived = original.ne("author_original_identifier") & ~verified
            frame["identity_status"] = np.where(derived, "candidate_derived_identity",
                                                 np.where(verified, "verified_queried_identifier", "original_identifier_match"))
            frame["identity_match_method"] = method
            frame["identity_display"] = [method + ("；名称/别名补链，需核对身份" if flag else
                                        "；后续查询并经 Gaia 官方核实" if checked else "；作者原始标识")
                                        for flag, checked in zip(derived, verified)]
            frame["matched_source_id"] = value
            frame["matched_release"] = version
            matches.append(frame)

    collect(sid, release, "same_release_exact_ID")
    dr3_id = sid if release == "DR3" else None
    tap = client or TapClient(timeout=15)
    if release == "DR4":
        try:
            result = dr3_links(target, client=tap)
            rows = result.get("rows", [])
            dr3_id = _reliable_unique(rows, "dr3_source_id")
            links.append(dict(direction="DR4→DR3", rows=rows,
                              status="unique" if dr3_id else "ambiguous_or_no_reliable_match"))
            if dr3_id:
                collect(dr3_id, "DR3", "official_unique_DR4_DR3_ID_link")
            else:
                notes.append("DR4→DR3 没有唯一可靠关联，未自动合并其候选成员记录。")
        except Exception as exc:
            links.append(dict(direction="DR4→DR3", status="request_failed", reason=str(exc)))
            notes.append("官方 DR4→DR3 关联请求失败；保留同版本直接匹配。")
    # DR2 source identifiers are a different family, including Roederer2018.
    if dr3_id:
        try:
            result = tap.query("SELECT * FROM gaiadr3.dr2_neighbourhood WHERE dr3_source_id=" + dr3_id)
            rows = result.get("rows", [])
            dr2_id = _reliable_unique(rows, "dr2_source_id")
            links.append(dict(direction="DR3→DR2", rows=rows,
                              status="unique" if dr2_id else "ambiguous_or_no_reliable_match"))
            if dr2_id:
                collect(dr2_id, "DR2", "official_unique_DR3_DR2_ID_link")
            else:
                notes.append("DR3→DR2 无唯一可靠关联，DR2 成员目录的查询覆盖不完整。")
        except Exception as exc:
            links.append(dict(direction="DR3→DR2", status="request_failed", reason=str(exc)))
            notes.append("DR2 跨版本关联请求失败；已取得的 DR3/DR4 成员命中仍有效。")
    if {'ra','dec'}.issubset(target) and coordinate_radius_arcsec:
        from .catalogue import lookup_coordinates
        coordinate=lookup_coordinates(target,coordinate_radius_arcsec,identities=identities,kinds=('stream',),catalogue=cat)
        if not coordinate.empty:
            matches.append(coordinate)
            notes.append('星流坐标结果为候选身份关联；未知历元、缺自行和拥挤天区歧义均保留，不强行认定同一恒星。')
    frame = pd.concat(matches, ignore_index=True) if matches else pd.DataFrame()
    relationships=[]
    if len(frame) and 'stream' in set(frame.kind):
        from ..streams.catalogue import DATA
        path=DATA/'literature_relationships.csv'
        if path.is_file():
            related=pd.read_csv(path,keep_default_na=False)
            papers=set(frame.catalogue_id)
            relationships=related[related.source_paper_id.isin(papers)|related.related_paper_id.isin(papers)].to_dict('records')
            frame['literature_versions']=[
                '; '.join(r['relationship_type']+': '+(r['related_paper_id'] if r['source_paper_id']==pid else r['source_paper_id'])
                          for r in relationships if pid in (r['source_paper_id'],r['related_paper_id']) and r['relationship_type']=='updated_release')
                for pid in frame.catalogue_id]
    incomplete = any(row["status"] != "unique" for row in links)
    status = ("matched_partial_coverage" if incomplete else "matched") if len(frame) else (
        "identity_unresolved" if incomplete else "not_in_collected_tables")
    if len(frame) and (frame.identity_status == "candidate_derived_identity").any():
        notes.append("部分候选由原始星名/明确别名补链得到，所用 Gaia ID 并非该论文原表提供；请核对身份关联证据。")
        if (frame.identity_status == "candidate_derived_identity").all():
            status = "candidate_identity_matches"
    if len(frame) and frame.identity_status.isin(['coordinate_candidate','coordinate_ambiguous']).all():
        status='coordinate_candidates'
    notes.append("未命中仅表示当前已收录成员表未发现；不代表非成员。无可靠 Gaia ID 的原始星名未按字符串猜测匹配。")
    meta = dict(target=dict(source_id=sid, release=release), catalogue_version=_version(cat),
                queried_at=utcnow(), links=links, status=status,coordinate_radius_arcsec=coordinate_radius_arcsec,literature_relationships=relationships)
    return dict(matches=frame, status=status, notes=notes, coverage=catalogue_status()["coverage"], metadata=meta)


def result_fingerprint(result):
    """Hash the actual saved joint rows, not just their random seed."""
    h = hashlib.sha256(fingerprint(dict(config=result.get("config", {}), version=VERSION)).encode())
    for branch, frame in sorted(result.get("samples", {}).items()):
        columns = [k for k in ("sample_id", *OBSERVATIONS, "input_valid", "E", "jr", "jphi", "jz",
                                "input_sha256", "dyn_input_sha256", "action_input_sha256") if k in frame]
        h.update(branch.encode())
        h.update(str((len(frame), columns)).encode())
        h.update(pd.util.hash_pandas_object(frame[columns], index=False).to_numpy().tobytes())
    for branch, frame in sorted(result.get("inputs", {}).items()):
        columns = [k for k in ("sample_id", *OBSERVATIONS, "input_valid") if k in frame]
        h.update(("input:" + branch).encode())
        h.update(pd.util.hash_pandas_object(frame[columns], index=False).to_numpy().tobytes())
    return h.hexdigest()


@lru_cache(maxsize=1)
def _mcmillan_potential(potential_hash):
    from ..potentials import model_spec
    from ..memory_potential import load_readonly_potential
    spec = model_spec("McMillan2017")
    if spec["sha256"] != potential_hash:
        raise ValueError("参考引力势文件发生变化")
    return load_readonly_potential(spec)


def reference_features(original, solar, n_requested=None):
    """Compute E and three actions from the SAME observations, without orbits."""
    from ..substructure.reference_frame import observation_frame, observation_digest
    from ..science import phase_space, matrix_digest
    from ..potentials import model_spec
    obs, notes = observation_frame(original, n_requested)
    before = observation_digest(obs)
    spec = model_spec("McMillan2017")
    with _SCIENCE_LOCK:
        pot, finder = _mcmillan_potential(spec["sha256"])
        pv = phase_space({k: obs[k].to_numpy() for k in obs}, solar)
        out = obs[["sample_id", "input_valid"]].copy()
        energy = np.full(len(obs), np.nan)
        good = np.isfinite(pv).all(axis=1)
        energy[good] = pot.potential(pv[good, :3]) + .5 * np.sum(pv[good, 3:] ** 2, axis=1)
        out["E"] = energy
        out["jr"] = np.nan
        out["jz"] = np.nan
        # Published jphi convention in these explicit reference profiles.
        out["jphi"] = -(pv[:, 0] * pv[:, 4] - pv[:, 1] * pv[:, 3])
        ids = np.flatnonzero(good & np.isfinite(energy) & (energy < 0))
        if len(ids):
            try:
                values = np.atleast_2d(finder(pv[ids]))
            except Exception:
                values = np.full((len(ids), 3), np.nan)
                for j, i in enumerate(ids):
                    try:
                        values[j] = finder(pv[i])
                    except Exception:
                        pass
            valid = np.isfinite(values).all(axis=1) & (values[:, :2] >= 0).all(axis=1)
            out.loc[ids[valid], "jr"] = values[valid, 0]
            out.loc[ids[valid], "jz"] = values[valid, 1]
    if before != observation_digest(obs):
        raise RuntimeError("参考转换改变了 MC 观测样本")
    return out, dict(observation_sha256=before, phase_space_sha256=matrix_digest(pv),
                     same_observations_verified=True, resampled=False, orbit_integration=False,
                     potential=spec, solar=solar, observation_notes=notes,
                     method="existing_project_coordinate_transform_and_AGAMA_ActionFinder",
                     caveat="文献逐星MC统计量与本参考瞬时变换不要求数值完全相等；框描述已收录参考成员散布，非内禀分布。")


def _profiles(catalogue):
    profiles = catalogue.get("profiles", {})
    return profiles if isinstance(profiles, dict) else {p["profile_id"]: p for p in profiles}


def evaluate_result(result, prefilter=True):
    from .engine import evaluate_box_models, SUMMARY_COLUMNS
    from ..substructure.reference_frame import observation_frame, observation_digest
    cat = load_catalogue()
    if not result.get("samples"):
        raise ValueError("请先完成并加载 MC 计算")
    signature = result_fingerprint(result)
    evaluation_id = fingerprint(dict(input=signature, catalogue=_version(cat), version=VERSION, prefilter=prefilter))
    prior = result.get("literature_association")
    if prior and prior.get("evaluation_id") == evaluation_id:
        return prior
    saved = load_result_evaluation(result)
    if saved and saved.get("evaluation_id") == evaluation_id:
        result["literature_association"] = saved
        return saved
    profiles = _profiles(cat)
    models = cat.get("models", [])
    summaries, flags, reference_samples, branch_meta = [], {}, {}, {}
    for branch, original in result["samples"].items():
        obs, _ = observation_frame(original, result.get("config", {}).get("n_samples"))
        if branch in result.get("inputs", {}):
            input_obs, _ = observation_frame(result["inputs"][branch], len(obs))
            if observation_digest(input_obs) != observation_digest(obs):
                raise ValueError("保存的 MC 输入与输出观测行不一致")
        for column in ("dyn_input_sha256", "action_input_sha256"):
            if column in original and "input_sha256" in original and not original[column].equals(original.input_sha256):
                raise ValueError("动力学和动作量 MC 输入指纹不一致")
        frames, info, errors = {}, {}, {}
        for profile_id in sorted({m.get("reference_profile_id") for m in models if m.get("reference_profile_id")}):
            profile = profiles.get(profile_id, {})
            solar = profile.get("solar", {})
            approved = (profile_id in READY_SOLAR and
                        profile.get("status") == "ready" and
                        profile.get("potential_name") == "McMillan2017" and
                        profile.get("action_sign") == "prograde_positive" and
                        all(solar.get(k) == v for k, v in READY_SOLAR[profile_id].items()))
            if not approved:
                errors[profile_id] = "参考势、太阳参数或符号尚未完整核实，未直接比较"
                continue
            try:
                frames[profile_id], info[profile_id] = reference_features(obs, solar, len(obs))
            except Exception as exc:
                errors[profile_id] = str(exc)
        chunks, fchunks = [], []
        by_profile = {}
        for model in models:
            by_profile.setdefault(model.get("reference_profile_id", "unverified"), []).append(model)
        for profile_id, subset in by_profile.items():
            feature = frames.get(profile_id, obs[["sample_id", "input_valid"]])
            comparable = {m.get("group_uid", m.get("group_key")): dict(
                compatible=profile_id in frames and m.get("status") == "ready",
                reason=(errors.get(profile_id, "validated_explicit_literature_reference_profile")
                        if m.get("status") == "ready" else m.get("status", "unverified_reference_model"))) for m in subset}
            rows, state, meta = evaluate_box_models(feature, subset, comparable=comparable,
                                                     prefilter=prefilter, branch=branch)
            chunks.append(rows)
            fchunks.append(state.set_index("sample_id"))
        if chunks:
            summaries.append(pd.concat(chunks, ignore_index=True))
            flags[branch] = pd.concat(fchunks, axis=1).reset_index()
        reference_samples[branch] = frames
        branch_meta[branch] = dict(reference_profiles=info, unavailable_profiles=errors,
                                   N_requested=len(obs), sample_id_order_sha256=hashlib.sha256(
                                       pd.util.hash_pandas_object(obs.sample_id, index=False).to_numpy().tobytes()).hexdigest())
    summary = pd.concat(summaries, ignore_index=True) if summaries else pd.DataFrame(columns=SUMMARY_COLUMNS)
    model_by_uid = {m.get("group_uid", m.get("group_key")): m for m in models}
    for column in ("catalogue_id", "reference", "short_reference", "reference_url", "source_url",
                   "grouping_version", "n_missing_reference"):
        summary[column] = [model_by_uid.get(uid, {}).get(column, "") for uid in summary.group_uid]
    out = dict(evaluation_id=evaluation_id, summary=summary,
               flags=flags, reference_samples=reference_samples,
               metadata=dict(version=VERSION, evaluation_id=evaluation_id, input_fingerprint=signature,
                             catalogue_version=_version(cat), created_at=utcnow(), prefilter=prefilter,
                             branches=branch_meta, model_snapshot=models, profile_snapshot=profiles,
                             interpretation="各参数中心±3倍参考成员散布的联合框内MC比例；非成员概率；未假定高斯或使用协方差"))
    result["literature_association"] = out
    if result.get("persistent", True):
        save_result_evaluation(result, out)
    return out


def evaluation_files(evaluation):
    """Yield exports in RAM; used by persistent runs and unsaved ZIP downloads."""
    from ..memory_exports import csv_bytes, parquet_bytes, json_bytes
    yield "summary.csv", csv_bytes(evaluation["summary"])
    yield "metadata.json", json_bytes(evaluation["metadata"])
    for i, (branch, frame) in enumerate(evaluation.get("flags", {}).items()):
        yield f"flags_{i}.parquet", parquet_bytes(frame)
    reference_index = []
    for i, (branch, profiles) in enumerate(evaluation.get("reference_samples", {}).items()):
        for j, (profile_id, frame) in enumerate(profiles.items()):
            yield f"reference_{i}_{j}.parquet", parquet_bytes(frame)
            reference_index.append(dict(branch=branch, profile_id=profile_id, file=f"reference_{i}_{j}.parquet"))
    yield "index.json", json_bytes(dict(evaluation_id=evaluation["evaluation_id"],
        branches=list(evaluation.get("flags", {})),
        reference_files=reference_index))


def save_result_evaluation(result, evaluation):
    root = inside_app(result["path"]) / "associations"
    dest = root / evaluation["evaluation_id"]
    dest.mkdir(parents=True, exist_ok=True)
    for name, data in evaluation_files(evaluation):
        (dest / name).write_bytes(data)
    write_json(root / "latest.json", dict(evaluation_id=evaluation["evaluation_id"]))


def load_result_evaluation(result):
    if not result.get("persistent", True):
        return result.get("literature_association")
    root = inside_app(result["path"]) / "associations"
    pointer = root / "latest.json"
    if not pointer.exists():
        return None
    key = read_json(pointer).get("evaluation_id", "")
    if len(key) != 64 or any(c not in "0123456789abcdef" for c in key):
        raise ValueError("无效的文献相容度保存索引")
    dest = root / key
    index = read_json(dest / "index.json")
    flags = {branch: pd.read_parquet(dest / f"flags_{i}.parquet") for i, branch in enumerate(index["branches"])}
    references = {}
    for entry in index.get("reference_files", []):
        name = entry["file"]
        if Path(name).name != name or not name.startswith("reference_") or not name.endswith(".parquet"):
            raise ValueError("无效的参考样本文件名")
        references.setdefault(entry["branch"], {})[entry["profile_id"]] = pd.read_parquet(dest / name)
    text_columns = {k: str for k in ("group_uid", "group_key", "group_name", "display_name", "kind",
                                     "paper_id", "catalogue_id", "substructure", "reference_profile_id")}
    return dict(evaluation_id=key, summary=pd.read_csv(dest / "summary.csv", dtype=text_columns),
                metadata=read_json(dest / "metadata.json"), flags=flags, reference_samples=references)
