"""Small, versioned literature relations and reference boxes.

No catalogue downloads, Gaia queries, stellar calculations or disk writes occur
when this module is imported or an already built catalogue is loaded.
"""
from __future__ import annotations

import hashlib
import json
from functools import lru_cache
from pathlib import Path

import pandas as pd


DATA = Path(__file__).resolve().parents[2] / "reference_data" / "associations"


def _read_frame(path):
    # pandas 1.5 (the existing web environment) has Arrow-backed strings but not
    # dtype_backend. Convert straight from Arrow to avoid a transient copy of
    # hundreds of thousands of long Python provenance strings.
    import pyarrow as pa
    import pyarrow.parquet as pq
    def dtype_mapper(dtype):
        if pa.types.is_string(dtype) or pa.types.is_large_string(dtype):
            return pd.StringDtype("pyarrow")
        # A nullable boolean remains compact when an older DTG table lacks
        # this extension field; object True/False/NaN would cost ~15 MB.
        return pd.BooleanDtype() if pa.types.is_boolean(dtype) else None
    frame = pq.read_table(path, memory_map=True).to_pandas(types_mapper=dtype_mapper)
    for column in frame.select_dtypes(include=["object"]).columns:
        frame[column] = frame[column].astype("string[pyarrow]")
    return frame


def _compact_metadata(frame):
    """Share repeated literature labels; keep exact IDs and per-star text intact."""
    for column in ("kind", "catalogue_id", "group_key", "identifier_family", "gaia_release",
                   "membership_role", "membership_status", "membership_definition", "identity_method",
                   "identity_evidence", "coordinate_frame", "coordinate_epoch_status", "notes",
                   "source_file", "source_file_sha256", "table_version", "source_table", "source_group",
                   "canonical_stream", "original_stream_name"):
        if column in frame:
            category = frame[column].astype("category")
            if category.memory_usage(deep=True) < frame[column].memory_usage(deep=True):
                frame[column] = category
    return frame


def identifier_family(release):
    value = str(release).upper().replace("GAIA", "").strip()
    if value in {"DR3", "EDR3", "EDR3_DR3"}:
        return "EDR3_DR3"
    return value


def _signature(root):
    manifest = json.loads((root / "manifest.json").read_text())
    paths = [root / name for name in ("manifest.json", "members.parquet", "groups.parquet", "models.json", "profiles.json")]
    for extension in manifest.get("extensions", []):
        entry = (root / extension).resolve()
        if not entry.is_relative_to(root.resolve()):
            raise ValueError("Association extension must remain inside its reference directory")
        paths.extend(entry / name for name in ("members.parquet", "groups.parquet", "models.json", "profiles.json"))
    corrections = manifest.get("model_corrections", []) + manifest.get("group_annotations", [])
    for name in corrections:
        path = (root / name).resolve()
        if not path.is_relative_to(root.resolve()) or not path.is_file():
            raise ValueError("Association correction must exist inside the catalogue directory")
        paths.append(path)
    return tuple((str(p), p.stat().st_mtime_ns, p.stat().st_size) for p in paths if p.exists())


@lru_cache(maxsize=1)
def _read_catalogue(path, signature):
    root = Path(path)
    manifest = json.loads((root / "manifest.json").read_text())
    members = _read_frame(root / "members.parquet")
    groups = _read_frame(root / "groups.parquet")
    models = json.loads((root / "models.json").read_text())
    profiles = json.loads((root / "profiles.json").read_text())
    # Extensions use exactly the same schema; stream tracks are not members.
    for extension in manifest.get("extensions", []):
        entry = (root / extension).resolve()
        if not entry.is_relative_to(root.resolve()):
            raise ValueError("Association extension must remain inside its reference directory")
        if (entry / "members.parquet").exists():
            members = pd.concat([members, _read_frame(entry / "members.parquet")], ignore_index=True)
        if (entry / "groups.parquet").exists():
            groups = pd.concat([groups, _read_frame(entry / "groups.parquet")], ignore_index=True)
        if (entry / "models.json").exists():
            models.extend(json.loads((entry / "models.json").read_text()))
        if (entry / "profiles.json").exists():
            extra = json.loads((entry / "profiles.json").read_text())
            if set(extra) & set(profiles):
                raise ValueError("An extension cannot overwrite an existing reference profile")
            profiles.update(extra)
    from .corrections import apply_group_annotations, apply_model_corrections
    for name in manifest.get("model_corrections", []):
        models = apply_model_corrections(models, json.loads((root / name).read_text()))
    for name in manifest.get("group_annotations", []):
        groups, models = apply_group_annotations(groups, models, json.loads((root / name).read_text()))
    selection = manifest.get("dodd2023_figure2")
    if selection is not None:
        dodd = groups.catalogue_id.eq("Dodd2023")
        original = dodd & groups.grouping_version.eq("original_clusters")
        excluded_ids = set(selection["excluded_cluster_ids"])
        excluded = original & groups.original_group_id.isin(excluded_ids)
        retained = original & ~excluded
        if int(retained.sum()) != selection["retained_cluster_count"] or int(excluded.sum()) != len(excluded_ids):
            raise ValueError("Dodd2023 Figs. 1–2 do not match the registered original clusters")
        groups = groups.assign(
            coverage=groups.coverage.mask(dodd, "complete_hierarchy_labels"),
            notes=groups.notes.mask(dodd, selection["note"]),
            status=groups.status.mask(retained, "published_assignment").mask(excluded, "excluded_by_author"),
        )
    members = _compact_metadata(members)
    if groups.group_key.duplicated().any():
        raise ValueError("Duplicate namespaced group_key in association catalogue")
    if (set(groups.kind.dropna()) | set(members.kind.dropna())) - {"dtg", "stream"}:
        raise ValueError("Association kind must be dtg or stream; track nodes are not membership rows")
    for value in members.gaia_source_id.dropna():
        if not isinstance(value, str):
            raise TypeError("Literature source identifiers must be strings")
    known = set(groups.group_key)
    if not set(members.group_key).issubset(known):
        raise ValueError("Association members reference unknown groups")
    identities = set(zip(groups.group_key, groups.kind, groups.catalogue_id))
    if any(row not in identities for row in zip(members.group_key, members.kind, members.catalogue_id)):
        raise ValueError("Association member namespace disagrees with group metadata")
    keys = [model["group_key"] for model in models]
    if len(keys) != len(set(keys)) or not set(keys).issubset(known):
        raise ValueError("Association models must have unique registered group keys")
    if any(model["reference_profile_id"] not in profiles for model in models):
        raise ValueError("Association model references an unknown physical profile")
    digest = hashlib.sha256()
    for source, _mtime, _size in signature:
        source = Path(source)
        digest.update(str(source.relative_to(root)).encode())
        digest.update(b"\0")
        digest.update(source.read_bytes())
        digest.update(b"\0")
    return dict(members=members, groups=groups, models=models, profiles=profiles,
                manifest=manifest, content_version=digest.hexdigest())


def load_catalogue(path=None):
    """Return the read-only catalogue; callers must not mutate returned frames."""
    root = Path(path or DATA).resolve()
    return _read_catalogue(str(root), _signature(root))


def lookup_members(source_id, release="DR3", kinds=None, catalogue=None):
    """Exact identity-family lookup, preserving every literature assignment.

    A caller must explicitly resolve DR4/DR3 or DR2/DR3 relationships before
    calling for another family. Name/alias-derived links remain labelled.
    """
    if not isinstance(source_id, str) or not source_id.isdecimal():
        raise ValueError("Gaia source ID must be an exact decimal string")
    data = catalogue if catalogue is not None else load_catalogue()
    members = data["members"]
    mask = members.gaia_source_id.eq(source_id) & members.identifier_family.eq(identifier_family(release))
    if kinds is not None:
        mask &= members.kind.isin([kinds] if isinstance(kinds, str) else kinds)
    hits = members.loc[mask].copy()
    return hits.merge(data["groups"], on=["kind", "catalogue_id", "group_key"], how="left", validate="many_to_one",suffixes=('','_group'))


def clear_catalogue_cache():
    _read_catalogue.cache_clear()
    _coordinate_index.cache_clear()


def _make_coordinate_index(cat):
    import numpy as np
    from scipy.spatial import cKDTree
    from ..streams.geometry import unit_vectors
    m=cat['members']
    if not {'ra','dec'}.issubset(m.columns):return []
    ra=pd.to_numeric(m.ra,errors='coerce').to_numpy(dtype=float,na_value=np.nan)
    dec=pd.to_numeric(m.dec,errors='coerce').to_numpy(dtype=float,na_value=np.nan)
    good=np.isfinite(ra)&np.isfinite(dec)&(np.abs(dec)<=90)
    epochs=pd.to_numeric(m.get('ref_epoch',pd.Series(float('nan'),index=m.index)),errors='coerce').fillna(-9999.)
    groups=[]
    for epoch in epochs[good].unique():
        idx=np.flatnonzero(good&epochs.eq(epoch).to_numpy())
        groups.append((float(epoch),idx,cKDTree(unit_vectors(ra[idx],dec[idx])),ra,dec))
    return groups


@lru_cache(maxsize=1)
def _coordinate_index(version):
    return _make_coordinate_index(load_catalogue())


def lookup_coordinates(target,radius_arcsec=2.,*,identities=None,kinds=('stream',),catalogue=None):
    """Indexed spherical candidates. Epoch-unknown rows stay explicitly uncertain.

    A conflicting ID in an already resolved Gaia family takes precedence over
    a small angular separation. Independent papers and ambiguous cones survive.
    """
    import numpy as np
    from astropy.coordinates import SkyCoord
    from astropy.time import Time
    from astropy import units as u
    from ..streams.geometry import unit_vectors,separation
    if not np.isfinite(radius_arcsec) or not 0<radius_arcsec<=60:raise ValueError('交叉匹配半径须在 0–60 arcsec')
    cat=catalogue or load_catalogue();members=cat['members'];identities=identities or {}
    if not {'ra','dec'}.issubset(members):return pd.DataFrame()
    indexes=_coordinate_index(cat['content_version']) if catalogue is None or cat is load_catalogue() else _make_coordinate_index(cat)
    found=[]
    for epoch,idx,tree,ra,dec in indexes:
        a,d=float(target['ra']),float(target['dec']);method='raw_coordinate_epoch_unverified'
        if epoch!=-9999. and target.get('ref_epoch') is not None:
            delta=epoch-float(target['ref_epoch'])
            if abs(delta)<1e-10:method='same_epoch_spherical_coordinate'
            elif all(target.get(k) is not None and np.isfinite(target[k]) for k in ('pmra','pmdec')):
                c=SkyCoord(ra=a*u.deg,dec=d*u.deg,pm_ra_cosdec=target['pmra']*u.mas/u.yr,
                    pm_dec=target['pmdec']*u.mas/u.yr,obstime=Time(target['ref_epoch'],format='jyear'))
                c=c.apply_space_motion(new_obstime=Time(epoch,format='jyear'));a,d=c.ra.deg,c.dec.deg
                method='target_PM_propagated_to_published_epoch'
            else:method='coordinate_epoch_difference_PM_missing'
        q=unit_vectors(a,d);radius=2*np.sin(np.deg2rad(radius_arcsec/3600)/2)
        local=tree.query_ball_point(q,radius+1e-15)
        for j in idx[local]:
            row=members.iloc[j]
            if kinds and row['kind'] not in kinds:continue
            sid=row.get('gaia_source_id');family=row.get('identifier_family')
            if pd.notna(sid) and family in identities:
                if sid!=identities[family]:continue
                # Already covered by the stronger precise ID relation.
                continue
            dist=float(np.rad2deg(separation(q,unit_vectors(ra[j],dec[j])))*3600)
            record=row.to_dict();record.update(match_distance_arcsec=dist,identity_match_method=method,
                identity_status='coordinate_candidate',identity_display=f'坐标候选 {dist:.4f} arcsec；{method}',
                matched_source_id=target['source_id'],matched_release=target['release'],coordinate_match_epoch=None if epoch==-9999 else epoch)
            if row.get('coordinate_frame') not in ('ICRS','icrs'):
                record['identity_display']+='；源坐标系定义未核实，原始等角坐标候选'
            found.append(record)
    if not found:return pd.DataFrame()
    result=pd.DataFrame(found)
    for pid,g in result.groupby('catalogue_id'):
        identities_here=set(zip(g.ra,g.dec,g.original_star_name))
        if len(identities_here)>1:
            result.loc[g.index,'identity_status']='coordinate_ambiguous'
            result.loc[g.index,'identity_display']+='；同一文献内有多个身份候选'
    return result.merge(cat['groups'],on=['kind','catalogue_id','group_key'],how='left',validate='many_to_one',suffixes=('','_group'))
