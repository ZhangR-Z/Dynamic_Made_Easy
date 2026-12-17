"""Read-only summaries and light exports of the existing membership registry.

No scientific classifications, aliases or identities are inferred here. The
runtime matcher continues to use catalogue.py, not a second membership index.
"""
from __future__ import annotations

import hashlib
import json

import numpy as np
import pandas as pd

from .catalogue import DATA

INVENTORY = DATA / 'inventory'
LIGHT_COLUMNS = (
    'record_uid', 'kind', 'catalogue_id', 'group_key', 'canonical_stream', 'original_stream_name',
    'original_star_name', 'gaia_source_id', 'gaia_release', 'identifier_family',
    'identity_method', 'identity_evidence', 'membership_role', 'membership_status',
    'membership_probability', 'raw_membership', 'ra', 'dec', 'ref_epoch', 'pmra', 'pmdec',
    'coordinate_frame', 'coordinate_epoch_status', 'source_table', 'source_row', 'source_file',
)
RELATION_KEY = ('kind', 'catalogue_id', 'group_key', 'original_star_name', 'identifier_family',
                'gaia_source_id', 'membership_role', 'source_table', 'source_row')
METRICS = (
    'relations', 'with_gaia_id', 'with_known_release', 'id_release_unknown', 'id_missing',
    'invalid_gaia_id', 'with_coordinates', 'coordinate_epoch_known', 'coordinate_epoch_unknown',
    'no_id_or_coordinates', 'member', 'candidate', 'detection_candidate', 'non_member',
    'unclassified', 'status_not_provided', 'other_status',
)


def _column(frame, name):
    return frame[name] if name in frame else pd.Series(pd.NA, index=frame.index, dtype='object')


def member_flags(members):
    sid = _column(members, 'gaia_source_id').astype('string').fillna('')
    has_id = sid.ne('')
    valid_id = (sid.str.fullmatch(r'[0-9]{1,19}').fillna(False) & sid.str.strip('0').ne('') &
                (sid.str.len().lt(19) | sid.le('9223372036854775807')))
    known_release = _column(members, 'gaia_release').isin(['DR2', 'EDR3', 'DR3', 'DR4'])
    ra = pd.to_numeric(_column(members, 'ra'), errors='coerce').to_numpy(dtype=float, na_value=np.nan)
    dec = pd.to_numeric(_column(members, 'dec'), errors='coerce').to_numpy(dtype=float, na_value=np.nan)
    coordinates = np.isfinite(ra) & np.isfinite(dec) & (ra >= 0) & (ra < 360) & (np.abs(dec) <= 90)
    epoch = pd.to_numeric(_column(members, 'ref_epoch'), errors='coerce').to_numpy(dtype=float, na_value=np.nan)
    status = _column(members, 'membership_status').astype('string').fillna('')
    flags = pd.DataFrame(dict(relations=1, with_gaia_id=has_id, with_known_release=has_id & known_release,
        id_release_unknown=has_id & ~known_release, id_missing=~has_id, invalid_gaia_id=has_id & ~valid_id,
        with_coordinates=coordinates, coordinate_epoch_known=coordinates & np.isfinite(epoch),
        coordinate_epoch_unknown=coordinates & ~np.isfinite(epoch), no_id_or_coordinates=~has_id & ~coordinates,
        member=status.eq('member'), candidate=status.eq('candidate'), detection_candidate=status.eq('detection_candidate'),
        non_member=status.eq('non-member'), unclassified=status.eq('unclassified'), status_not_provided=status.eq(''),
        other_status=~status.isin(['member', 'candidate', 'detection_candidate', 'non-member', 'unclassified', ''])),
        index=members.index)
    return flags.astype('int64')


def aggregate(members, flags, keys):
    summary = pd.concat([members[list(keys)], flags], axis=1).groupby(list(keys), observed=True).sum()
    reliable = flags.with_known_release.eq(1) & flags.invalid_gaia_id.eq(0)
    identities = members.loc[reliable, list(keys) + ['identifier_family', 'gaia_source_id']].drop_duplicates()
    summary['known_gaia_identity_keys'] = identities.groupby(list(keys), observed=True).size()
    summary['known_gaia_identity_keys'] = summary.known_gaia_identity_keys.fillna(0).astype('int64')
    # These are original labels, not remapped into a uniform member/non-member scale.
    for column in ('membership_role', 'membership_status'):
        values = _column(members, column).astype('string').fillna('(not provided)')
        grouped = pd.concat([members[list(keys)], values.rename('_value')], axis=1).groupby(list(keys), observed=True)
        summary[column + '_counts'] = grouped._value.agg(
            lambda s: json.dumps({str(k): int(v) for k, v in s.value_counts().items()}, ensure_ascii=False, sort_keys=True))
    return summary.reset_index()


def lightweight_members(members):
    """Keep exact identities and literature relations; metadata joins by group_key."""
    out = members.reindex(columns=LIGHT_COLUMNS).copy()
    missing = out.record_uid.isna()
    if missing.any():
        columns = members.reindex(columns=RELATION_KEY).astype('string').fillna('')
        out['record_uid'] = out.record_uid.astype('string')
        out.loc[missing, 'record_uid'] = ['relation:' + hashlib.sha256(
            json.dumps(list(row), ensure_ascii=False, separators=(',', ':')).encode()).hexdigest()
            for row in columns.loc[missing].itertuples(index=False, name=None)]
    if out.record_uid.duplicated().any():
        raise ValueError('Duplicate literature relation identifiers; review without silently dropping records')
    return out.reset_index(drop=True)


def build_inventory(catalogue, source_inventory=None):
    """Create summaries from actual indexed rows, including empty catalogues."""
    members, groups = catalogue['members'], catalogue['groups']
    flags = member_flags(members)
    group_stats = aggregate(members, flags, ('kind', 'catalogue_id', 'group_key'))
    group_inventory = groups.merge(group_stats, on=['kind', 'catalogue_id', 'group_key'], how='left', validate='one_to_one')
    model_by_group = {m['group_key']: m for m in catalogue.get('models', [])}
    group_inventory['has_reference_box'] = group_inventory.group_key.isin(model_by_group)
    group_inventory['reference_box_enabled'] = group_inventory.group_key.map(lambda k:
        model_by_group.get(k, {}).get('status') == 'ready' and
        catalogue['profiles'].get(model_by_group[k]['reference_profile_id'], {}).get('status') == 'ready')
    group_inventory['reference_profile_id'] = group_inventory.group_key.map(lambda k: model_by_group.get(k, {}).get('reference_profile_id'))
    for key in (*METRICS, 'known_gaia_identity_keys'):
        group_inventory[key] = group_inventory[key].fillna(0).astype('int64')
    papers = groups[['kind', 'catalogue_id', 'reference', 'reference_url', 'source_url']].drop_duplicates(['kind', 'catalogue_id'])
    paper_stats = aggregate(members, flags, ('kind', 'catalogue_id'))
    papers = papers.merge(paper_stats, on=['kind', 'catalogue_id'], how='left', validate='one_to_one')
    for label, selection in [('registered_groups', group_inventory),
                             ('groups_with_relations', group_inventory[group_inventory.relations.gt(0)]),
                             ('enabled_reference_boxes', group_inventory[group_inventory.reference_box_enabled])]:
        count = selection.groupby(['kind', 'catalogue_id'], observed=True).size().rename(label).reset_index()
        papers = papers.merge(count, on=['kind', 'catalogue_id'], how='left')
    coverage = {c['catalogue_id']: c for c in catalogue['manifest'].get('coverage_catalogues', [])}
    papers['coverage'] = papers.catalogue_id.map(lambda k: coverage.get(k, {}).get('coverage', ''))
    papers['coverage_notes'] = papers.catalogue_id.map(lambda k: coverage.get(k, {}).get('compatibility_note', ''))
    sources = source_inventory.copy() if source_inventory is not None else pd.DataFrame()
    if not sources.empty:
        pending = sources[~sources.paper_id.isin(papers.catalogue_id)].drop_duplicates('paper_id')
        extra = pd.DataFrame([dict(kind='stream', catalogue_id=row.paper_id, reference=row.get('reference', ''),
            reference_url=row.get('reference_url', ''), coverage='source_acquired_not_indexed',
            coverage_notes='原表已取得，尚无可查询身份记录；原因见逐源清单。') for _, row in pending.iterrows()])
        papers = pd.concat([papers, extra], ignore_index=True)
        counts = sources.groupby('paper_id', observed=True).agg(source_products=('source_file', 'nunique'),
            raw_product_rows_not_unique=('raw_rows', 'sum')).reset_index().rename(columns={'paper_id': 'catalogue_id'})
        papers = papers.merge(counts, on='catalogue_id', how='left')
        row_count = papers.set_index('catalogue_id').relations.fillna(0).to_dict()
        sources['indexed_paper_relations'] = sources.paper_id.map(row_count).fillna(0).astype('int64')
        sources['review_state'] = np.where(sources.indexed_paper_relations.gt(0), 'paper_has_indexed_evidence', 'not_indexed')
        sources['review_notes'] = sources.paper_id.map({
            'lit_Ibata2017': '构建程序明确跳过：原表概率定义/单位未核实；旧状态 adapter_reused 不代表已导入。',
            'new_SgrGMM2021': '尚未核实作者成员选择阈值；原始搜索表没有整体作为成员导入。',
            'new_WylieDeBoer2012': 'Table 1 为无显式坐标的参数随访表；Table 5 的紧凑时分秒坐标尚未适配，不应称为非恒星。',
        }).fillna('逐源产品可能为同篇论文的重复格式；按论文去重关系数统计，不相加 imported_rows。')
    for key in (*METRICS, 'known_gaia_identity_keys', 'registered_groups', 'groups_with_relations', 'enabled_reference_boxes'):
        papers[key] = papers[key].fillna(0).astype('int64')
    papers['index_status'] = np.where(papers.relations.gt(0), 'indexed', 'no_indexed_member_relations')
    group_inventory = group_inventory.sort_values(['kind', 'catalogue_id', 'group_key'], kind='stable').reset_index(drop=True)
    papers = papers.sort_values(['kind', 'catalogue_id'], kind='stable').reset_index(drop=True)
    issues = members.loc[flags.id_release_unknown.eq(1) | flags.invalid_gaia_id.eq(1) | flags.no_id_or_coordinates.eq(1),
                         [k for k in LIGHT_COLUMNS if k in members]].copy()
    issues['issue'] = [ '; '.join(k for k in ('id_release_unknown', 'invalid_gaia_id', 'no_id_or_coordinates') if flags.loc[i, k])
                       for i in issues.index]
    totals = aggregate(members, flags, ('kind',))
    return dict(catalogues=papers, groups=group_inventory, sources=sources, identity_issues=issues, totals=totals)
