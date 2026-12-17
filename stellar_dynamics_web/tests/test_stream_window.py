import json
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from streamlit.testing.v1 import AppTest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sdw.streams.geometry import unit_vectors
from sdw.streams.engine import candidate_tracks
from sdw.streams.plots import window_figure
from sdw.streams.service import evaluate_result
from sdw.streams.window import TAN_LIMIT, _visible_paths, tangent_basis, window_tracks
from tests import test_streams as fixtures


class WindowGeometryTests(unittest.TestCase):
    def test_crossings_gaps_and_isolated_points(self):
        def paths(ra, dec, valid=None, breaks=None):
            # At ICRS (0, 0), east is Y, north is Z, forward is X.
            local = unit_vectors(ra, dec)[:, [1, 2, 0]]
            valid = np.ones(len(ra), bool) if valid is None else np.asarray(valid, bool)
            breaks = np.zeros(len(ra), bool) if breaks is None else np.asarray(breaks, bool)
            return _visible_paths(local, valid, breaks)
        edge, = paths([352, 8], [0, 0])
        np.testing.assert_allclose(edge, [[-TAN_LIMIT, 0], [TAN_LIMIT, 0]])
        self.assertEqual(paths([352, 8], [0, 0], breaks=[0, 1]), [])
        self.assertEqual(paths([352, 0, 8], [0, 0, 0], valid=[1, 0, 1]), [])
        self.assertEqual(paths([177, 182], [0, 0]), [])
        flat = paths([357, 358, 2, 3], [0]*4, breaks=[0, 0, 1, 0])
        self.assertEqual([len(p) for p in flat], [2, 2])
        node, = paths([4.8], [4.8])  # In the corner, more than 5° from the target.
        self.assertEqual(node.shape, (1, 2))
        self.assertGreater(np.linalg.norm(node[0]), TAN_LIMIT)
        edge_node, = paths([5.], [0.])
        np.testing.assert_allclose(edge_node[0], [TAN_LIMIT, 0.])

    def test_real_window_matches_notebook_and_spherical_distances(self):
        tracks = window_tracks(160., 42.)
        self.assertEqual({t['track_id'] for t in tracks}, {
            'GD-1-I21', 'GD-1-I24', 'GD-1-PB18', 'Gaia-5-M18', 'New-11-I24', 'PS1-E-B16'})
        self.assertEqual(sum(t['default_on'] for t in tracks), 4)
        eval_points = {h['track']['track_id']: h['nearest'] for h in
                       candidate_tracks(dict(ra=160., dec=42.), 'extended')}
        for track in tracks:
            self.assertEqual(track['nearest'], eval_points[track['track_id']])
            self.assertTrue(all(np.abs(p).max() <= TAN_LIMIT + 1e-10 for p in track['paths']))
        self.assertIs(window_tracks(160., 42.), tracks)

    def test_icrs_display_preserves_positions_across_zero_ra(self):
        target = dict(ra=.25, dec=60.)
        ra, dec = [359.75, .75], [59.3, 60.9]
        local = unit_vectors(ra, dec) @ tangent_basis(target['ra'], target['dec'])
        track = dict(stream_id='wrap', track_id='wrap-ref', default_on=True,
                     paths=_visible_paths(local, np.ones(2, bool), np.zeros(2, bool)),
                     nearest=dict(ra=ra[0], dec=dec[0], angular_offset_deg=.75))
        track['nearest_xy'] = track['paths'][0][0]
        fig = window_figure(target, [track], track)
        line, closest, star = fig.data
        np.testing.assert_allclose(np.asarray(line.x)[[0, -2]], [-.25, .75], atol=1e-10)
        np.testing.assert_allclose(np.asarray(line.y)[[0, -2]], dec, atol=1e-10)
        np.testing.assert_allclose(np.asarray(line.customdata)[[0, -2]], ra, atol=1e-10)
        np.testing.assert_allclose(closest.x, [.25, -.25], atol=1e-10)
        np.testing.assert_allclose(closest.y, [60., 59.3], atol=1e-10)
        self.assertEqual(list(star.x), [.25])
        self.assertEqual(list(star.y), [60.])
        self.assertIn('0', fig.layout.xaxis.ticktext)
        self.assertTrue(any(float(tick) > 350. for tick in fig.layout.xaxis.ticktext))


class WindowUITests(unittest.TestCase):
    script = """import streamlit as st
from sdw.streams.ui import result_panel
result_panel(st.session_state.get('result'), target=st.session_state.get('target'))
"""

    def test_confirmed_target_without_mc_and_display_filter(self):
        target = dict(ra=160., dec=42., release='DR3', source_id='1234567890123456789')
        at = AppTest.from_string(self.script, default_timeout=30)
        at.session_state['target'] = target
        with patch('sdw.streams.ui.evaluate_result', side_effect=AssertionError('unexpected MC comparison')):
            at.run()
            self.assertFalse(at.get('plotly_chart'))
            at.button(key='stream_window_open').click().run()
            self.assertFalse(at.exception)
            figure = json.loads(at.get('plotly_chart')[0].proto.spec)
            lines = {t['name']: t for t in figure['data']}
            self.assertEqual(lines['目标星']['x'], [160.])
            self.assertEqual(lines['目标星']['y'], [42.])
            self.assertEqual(figure['layout']['xaxis']['title']['text'], 'ICRS RA [deg]')
            self.assertEqual(figure['layout']['yaxis']['title']['text'], 'ICRS Dec [deg]')
            self.assertEqual(lines['GD-1-I24']['line']['dash'], 'dash')
            self.assertEqual(sum(a['text'] == 'GD-1' for a in figure['layout']['annotations']), 1)
            at.selectbox(key='stream_window_mark').select('PS1-E-B16').run()
            self.assertTrue(any('标注 PS1-E-B16' in v.value for v in at.caption))
            at.checkbox(key='stream_window_only_on').check().run()
            self.assertFalse(at.exception)
            filtered = json.loads(at.get('plotly_chart')[0].proto.spec)
            self.assertNotIn('GD-1-I24', {t['name'] for t in filtered['data']})
            self.assertTrue(any('4 条可见轨迹' in v.value for v in at.caption))
            at.session_state['target'] = dict(target, ra=0., dec=-5.)
            at.run()
            self.assertFalse(at.get('plotly_chart'))

    def test_query_with_no_candidates_still_shows_window(self):
        result = fixtures.ServiceTests().result()
        result['config']['target'].update(ra=160., dec=42.)
        frame = result['samples']['custom']
        frame['ra'], frame['dec'] = 160., 42.
        at = AppTest.from_string(self.script, default_timeout=30)
        at.session_state['result'] = result
        with patch('sdw.streams.ui.evaluate_result', wraps=evaluate_result) as compute:
            at.run()
            at.selectbox(key='stream_search_mode').select('fixed1').run()
            at.button(key='stream_track_compute').click().run()
            self.assertFalse(at.exception)
            self.assertTrue(any('没有候选' in n.value for n in at.info))
            self.assertTrue(any('6 条可见轨迹' in c.value for c in at.caption))
            self.assertTrue(at.get('plotly_chart'))
            at.checkbox(key='stream_window_only_on').check().run()
            compute.assert_called_once()

    def test_selected_candidate_and_current_target_preview(self):
        result = fixtures.ServiceTests().result()
        target = result['config']['target']
        target.update(ra=160., dec=42.)
        frame = result['samples']['custom']
        frame['ra'], frame['dec'] = target['ra'], target['dec']
        at = AppTest.from_string(self.script, default_timeout=30)
        at.session_state['result'] = result
        at.session_state['target'] = target
        with patch('sdw.streams.ui.evaluate_result', wraps=evaluate_result) as compute:
            at.run()
            at.selectbox(key='stream_search_mode').select('extended').run()
            at.button(key='stream_track_compute').click().run()
            details = at.session_state['result']['stream_tracks']['branches'][0]['details']
            at.selectbox(key='stream_detail').select(1).run()
            self.assertFalse(at.exception)
            detail = details[1]
            angle = detail['nearest']['angular_offset_deg']
            self.assertTrue(any(f"标注 {detail['track']['track_id']} · 最近天球角距 {angle:.3f}°" in c.value
                                and '三维间距' in c.value for c in at.caption))
            at.session_state['target'] = dict(target, ra=60., dec=35., source_id='6789012345678901234')
            at.run()
            at.radio(key='stream_window_target_choice').set_value('当前确认目标').run()
            self.assertFalse(at.exception)
            self.assertTrue(any('0 条可见轨迹' in c.value for c in at.caption))
            figure = json.loads(at.get('plotly_chart')[0].proto.spec)
            self.assertEqual([t['name'] for t in figure['data']], ['目标星'])
            self.assertIn('6789012345678901234', figure['data'][0]['hovertemplate'])
            compute.assert_called_once()


if __name__ == '__main__':
    unittest.main()
