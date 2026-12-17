"""Reproducible, local-only exports of the existing DTG/stream index.

Run from the checkout root: .venv/bin/python -B stellar_dynamics_web/scripts/organize_membership_catalogues.py
Raw tables, runtime membership relations and scientific models are read only.
"""
from __future__ import annotations

import hashlib
from pathlib import Path
import sys

APP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(APP))

import pandas as pd
from sdw.associations.catalogue import DATA, load_catalogue, _signature
from sdw.associations.inventory import INVENTORY, RELATION_KEY, build_inventory, lightweight_members
from sdw.common import dumps, utcnow


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source = APP/'reference_data/streams/member_source_inventory.csv'
    paths = [Path(p) for p, _, _ in _signature(DATA)] + [source]
    before = {str(p.relative_to(APP.parent)): sha(p) for p in paths}
    catalogue = load_catalogue()
    sources = pd.read_csv(source, keep_default_na=False)
    sources['raw_rows'] = pd.to_numeric(sources.raw_rows, errors='raise')
    inventory = build_inventory(catalogue, sources)
    duplicates = int(catalogue['members'].duplicated(list(RELATION_KEY)).sum())
    if duplicates:
        raise ValueError(f'{duplicates} exact relation duplicates; review before exporting')
    INVENTORY.mkdir(exist_ok=True)
    names = dict(catalogues='catalogue_inventory.csv', groups='group_inventory.csv',
                 sources='stream_source_inventory.csv', identity_issues='identity_review.csv', totals='membership_totals.csv')
    for key, name in names.items():
        inventory[key].to_csv(INVENTORY/name, index=False, encoding='utf-8-sig')
    member_names = []
    for kind in ('dtg', 'stream'):
        original = catalogue['members'][catalogue['members'].kind.eq(kind)]
        light = lightweight_members(original)
        name = f'{kind}_members.parquet'
        light.to_parquet(INVENTORY/name, index=False, compression='zstd')
        # Round-trip string IDs, row order and every retained original column.
        loaded = pd.read_parquet(INVENTORY/name)
        for column in light:
            pd.testing.assert_series_equal(loaded[column], light[column], check_dtype=False, check_categorical=False)
        if not loaded.gaia_source_id.dropna().map(lambda x: isinstance(x, str)).all():
            raise TypeError('Source IDs lost their string type in export')
        member_names.append(name)
    after = {str(p.relative_to(APP.parent)): sha(p) for p in paths}
    if before != after:
        raise RuntimeError('Source catalogue changed during inventory generation')
    manifest = dict(schema='literature-membership-inventory-1', created_at=utcnow(),
        catalogue_version=catalogue['content_version'], source_sha256=before,
        sources_unchanged=True, exact_duplicate_relation_rows=duplicates,
        counts=inventory['totals'].to_dict('records'),
        registered_papers=catalogue['groups'].groupby('kind', observed=True).catalogue_id.nunique().to_dict(),
        indexed_papers=catalogue['members'].groupby('kind', observed=True).catalogue_id.nunique().to_dict(),
        registered_groups=catalogue['groups'].kind.value_counts().to_dict(),
        source_products=len(sources), acquired_stream_papers=int(sources.paper_id.nunique()),
        all_inventory_papers=len(inventory['catalogues']),
        original_membership_rows=len(catalogue['members']),
        index_memory_bytes=int(catalogue['members'].memory_usage(deep=True).sum()),
        outputs={name: dict(sha256=sha(INVENTORY/name), bytes=(INVENTORY/name).stat().st_size)
                 for name in [*names.values(), *member_names]},
        limitations=[
            'Counts describe literature relationships, not unique physical stars or confirmed members.',
            'DTG membership_status is not supplied; preserve the original membership_role instead.',
            'Gaia EDR3 and DR3 share the identity family. DR2 and DR4 require explicit official cross-links.',
            'Unknown release IDs cannot be exact-matched across releases; unknown coordinate epochs remain uncertain candidates.',
            'Raw-product row totals may count repeated file formats; they are not member counts.',
            'These exports are documentation and downloads, not a second runtime matching database.',
        ])
    (INVENTORY/'manifest.json').write_text(dumps(manifest)+'\n', encoding='utf-8')
    print(dumps(dict(destination=str(INVENTORY), relations=manifest['original_membership_rows'],
                     registered_papers=manifest['registered_papers'], indexed_papers=manifest['indexed_papers'],
                     review_rows=len(inventory['identity_issues']), sources_unchanged=True)))


if __name__ == '__main__':
    main()
