"""Regressions found in the December code and membership catalogue review."""
import copy
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import zipfile

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sdw.common import dumps, write_json
from sdw.paths import RUNTIME
from sdw.storage import load_run
from sdw.ui_helpers import cached_run
from sdw.gc_dwarf.service import evaluate_result, restore_evaluation


def saved_fixture(path):
    from sdw.gc_dwarf.catalogue import load_catalogue
    obj = next(o for o in load_catalogue()['objects'] if o['name'] == 'NGC 104')
    target = dict(source_id='5853498713190525697', release='DR3', ref_epoch=2016.,
                  **{k: obj[k] for k in ('ra', 'dec', 'pmra', 'pmdec')})
    config = dict(run_id='original_run', target=target, n_samples=3, seed=7,
                  branches=[dict(key='custom', status='ok', median=obj['distance'])],
                  final_rv=dict(value=obj['rv'], error=1.), missing_correlations='independent')
    write_json(path / 'config.json', config)
    write_json(path / 'status.json', dict(state='complete'))
    write_json(path / 'metadata.json', dict(mode='regression fixture; not a real target'))
    frame = pd.DataFrame(dict(sample_id=[2, 0, 1], source_id=[target['source_id']] * 3,
        **{k: np.full(3, obj[k]) for k in ('ra', 'dec', 'distance', 'pmra', 'pmdec', 'rv')}))
    frame.to_parquet(path / '5853498713190525697_samples_custom.parquet', index=False)
    frame.to_parquet(path / '5853498713190525697_inputs_custom.parquet', index=False)
    return config, frame


class ReviewRegressions(unittest.TestCase):
    def test_pandas_missing_values_are_json_null_without_losing_source_id(self):
        value = dict(source_id='5853498713190525697', missing=[pd.NA, pd.NaT, np.nan],
                     measured_zero=0., flag=False)
        decoded = json.loads(dumps(value))
        self.assertEqual(decoded, dict(source_id=value['source_id'], missing=[None] * 3,
                                       measured_zero=0., flag=False))

    def test_saved_mc_can_compute_and_reload_gc_without_resampling(self):
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            path = Path(tmp); config, frame = saved_fixture(path)
            result = load_run(path)
            self.assertEqual(result['run_id'], config['run_id'])
            self.assertTrue(result['persistent'])
            pd.testing.assert_frame_equal(result['inputs']['custom'], frame)
            self.assertIn('mode', result['metadata'])
            with patch('sdw.sampling.generate_samples', side_effect=AssertionError('no resampling')):
                evaluation = evaluate_result(result)
                reloaded = restore_evaluation(load_run(path))
            self.assertEqual(reloaded['evaluation_id'], evaluation['evaluation_id'])
            self.assertEqual(evaluation['branches'][0]['n_samples'], len(frame))
            pd.testing.assert_frame_equal(result['samples']['custom'], frame)

    def test_old_run_without_optional_files_and_null_sample_id(self):
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            path = Path(tmp); config, frame = saved_fixture(path)
            config.pop('run_id'); write_json(path / 'config.json', config)
            (path / 'metadata.json').unlink()
            (path / '5853498713190525697_inputs_custom.parquet').unlink()
            result = load_run(path)
            self.assertEqual(result['run_id'], path.name)
            self.assertEqual(result['metadata'], {})
            frame.loc[0, 'sample_id'] = np.nan
            frame.to_parquet(path / '5853498713190525697_samples_custom.parquet', index=False)
            with self.assertRaisesRegex(ValueError, 'sample_id'):
                load_run(path)

    def test_metadata_and_inputs_changes_invalidate_single_cached_run(self):
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            path = Path(tmp); _, frame = saved_fixture(path)
            state = {}; first = cached_run(state, path)
            write_json(path / 'metadata.json', dict(updated=True))
            second = cached_run(state, path)
            self.assertIsNot(first, second)
            self.assertTrue(second['metadata']['updated'])
            frame.loc[0, 'rv'] += 3.
            frame.to_parquet(path / '5853498713190525697_inputs_custom.parquet', index=False)
            third = cached_run(state, path)
            self.assertIsNot(second, third)
            self.assertEqual(third['inputs']['custom'].loc[0, 'rv'], frame.loc[0, 'rv'])

    def test_cached_gc_checks_both_samples_and_observation_configuration(self):
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            path = Path(tmp); config, frame = saved_fixture(path)
            result = dict(run_id='fixture', persistent=False, config=config, samples={'custom': frame})
            evaluate_result(result)
            changed = copy.deepcopy(result)
            changed['config']['target']['ra'] += .1
            with self.assertRaisesRegex(ValueError, '观测配置'):
                restore_evaluation(changed)
            changed = copy.deepcopy(result)
            changed['samples']['custom'].loc[0, 'rv'] += 1.
            with self.assertRaisesRegex(ValueError, 'MC 样本'):
                restore_evaluation(changed)

    def test_nullable_boolean_stays_compact_when_dtg_column_is_absent(self):
        from sdw.associations.catalogue import _read_frame
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            path = Path(tmp) / 'members.parquet'
            pd.DataFrame(dict(gaia_source_id=['5853498713190525697'] * 2,
                              has_verified_gaia_identity=[True, False])).to_parquet(path, index=False)
            streams = _read_frame(path)
            dtg = pd.DataFrame(dict(gaia_source_id=pd.Series(['1'], dtype='string[pyarrow]')))
            both = pd.concat([dtg, streams], ignore_index=True)
            self.assertEqual(str(both.has_verified_gaia_identity.dtype), 'boolean')
            self.assertTrue(pd.isna(both.has_verified_gaia_identity.iloc[0]))
            self.assertEqual(both.has_verified_gaia_identity.iloc[1:].tolist(), [True, False])

    def test_literature_links_require_coordinates_epoch_and_catalogue_version(self):
        from sdw.associations.service import current_membership_matches, membership_query_signature
        target = dict(source_id='5853498713190525697', release='DR3', ra=1., dec=2., ref_epoch=2016.)
        hits = pd.DataFrame([dict(membership_status='candidate')])
        query = dict(target=target, target_signature=membership_query_signature(target),
                     catalogue_version='version1', payload=dict(matches=hits, metadata=dict(coordinate_radius_arcsec=2.)))
        self.assertIs(current_membership_matches(query, target, catalogue_version='version1'), hits)
        for field in ('ra', 'dec', 'ref_epoch'):
            self.assertIsNone(current_membership_matches(query, dict(target, **{field: 10.}), catalogue_version='version1'))
        self.assertIsNone(current_membership_matches(query, target, catalogue_version='version2'))

    def test_shipped_stream_registry_has_actual_counts(self):
        from sdw.associations.catalogue import load_catalogue

        catalogue = load_catalogue()
        version = catalogue["manifest"]["stream_extension"]
        self.assertIn("stellar_streams", catalogue["manifest"]["extensions"])
        self.assertEqual(int(catalogue["members"].kind.eq("stream").sum()), version["rows"])
        self.assertEqual(int(catalogue["groups"].kind.eq("stream").sum()), version["groups"])

    def test_equal_size_plot_edit_invalidates_memory_zip(self):
        from sdw.memory_exports import revision
        result = dict(run_id='fixture', plots={'stream_tracks/figure.html': b'old'})
        before = revision(result)
        result['plots']['stream_tracks/figure.html'] = b'new'
        self.assertNotEqual(before, revision(result))

    def test_persistent_observation_zip_contains_saved_figures(self):
        from sdw.gc_dwarf.service import observation_zip
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            path = Path(tmp); saved_fixture(path)
            figure = path/'gc_dwarf'/'figures'/'comparison.html'; figure.parent.mkdir(parents=True)
            figure.write_bytes(b'exported fixture plot')
            with zipfile.ZipFile(io.BytesIO(observation_zip(dict(persistent=True,path=path)))) as archive:
                self.assertEqual(archive.read('gc_dwarf/figures/comparison.html'),b'exported fixture plot')

    def test_release_view_drops_derived_plot_buffers_but_keeps_independent_observations(self):
        from sdw.ui_helpers import clear_view_cache
        observation = object()
        state = dict(_gc_observation_result=observation, _gc_existing_html=b'large', _gc_existing_plot='figure',
                     _gc_existing_zip=b'zip', _stream_html=b'large', _stream_plot='figure',
                     _literature_projection='figure', _literature_projection_html=b'large')
        clear_view_cache(state)
        self.assertEqual(state, dict(_gc_observation_result=observation))


if __name__ == '__main__':
    unittest.main()
