import sys,unittest,copy
import re
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from unittest.mock import patch
import pandas as pd
import streamlit.file_util as file_util
from streamlit.testing.v1 import AppTest
from sdw.paths import RUNTIME,APP
from sdw.streams.service import evaluate_result
from sdw.gc_dwarf.engine import sample_digest
from tests import test_streams as fixtures
file_util.get_streamlit_file_path=lambda *parts:str(RUNTIME.joinpath('streamlit',*parts))


class StreamUITests(unittest.TestCase):
    def test_explicit_calculation_and_plots_modes_inventory_do_not_recompute(self):
        script="import streamlit as st\nfrom sdw.streams.ui import result_panel\nresult_panel(st.session_state['result'])"
        result=fixtures.ServiceTests().result();at=AppTest.from_string(script,default_timeout=30);at.session_state['result']=result
        before=sample_digest(result['samples']['custom'])
        with patch('sdw.streams.ui.evaluate_result',wraps=evaluate_result) as compute,patch('numpy.random.default_rng',side_effect=AssertionError('resample')):
            at.run();self.assertFalse(at.exception);compute.assert_not_called()
            at.button(key='stream_track_compute').click().run();self.assertFalse(at.exception);compute.assert_called_once()
            at.button(key='stream_plot').click().run();self.assertFalse(at.exception);compute.assert_called_once()
            at.selectbox(key='stream_search_mode').select('fixed2').run();self.assertTrue(any('不对应' in x.value for x in at.warning))
            at.button(key='stream_inventory_all_streams.csv').click().run();self.assertFalse(at.exception);compute.assert_called_once()
            self.assertTrue(any(len(d.value)==147 for d in at.dataframe))
        self.assertEqual(before,sample_digest(result['samples']['custom']))
    def test_member_queries_and_track_geometry_are_independent(self):
        from sdw.streams.catalogue import load_catalogue
        result=fixtures.ServiceTests().result();track=load_catalogue()['tracks'][0]
        # Candidate literature evidence is explicitly synthetic; real asset lookup
        # and epoch behavior are tested separately in test_streams.
        row=dict(kind='stream',canonical_stream=track['stream_id'],display_name=track['stream_id'],
                 reference='synthetic paper',membership_role='candidate',membership_status='candidate',membership_probability=.6)
        script="import streamlit as st\nfrom sdw.streams.ui import result_panel\nresult_panel(st.session_state['result'])"
        at=AppTest.from_string(script,default_timeout=30);at.session_state['result']=result
        from sdw.associations.service import catalogue_status,membership_query_signature
        at.session_state['_literature_member_query']=dict(target=result['config']['target'],
            target_signature=membership_query_signature(result['config']['target']),
            catalogue_version=catalogue_status()['version'],
            payload=dict(matches=pd.DataFrame([row]),metadata=dict(coordinate_radius_arcsec=2.)))
        at.run();at.button(key='stream_track_compute').click().run();self.assertFalse(at.exception)
        self.assertTrue(any('synthetic paper' in str(d.value) for d in at.dataframe))
        # Spatial results absent must not destroy the independent evidence payload.
        self.assertEqual(len(at.session_state['_literature_member_query']['payload']['matches']),1)
    def test_main_page_modules_follow_main_dynamics_controls(self):
        from tests.test_memory_results import synthetic_result
        at = AppTest.from_file(str(APP/'app.py'), default_timeout=30).run()
        self.assertFalse(at.exception)
        headings = [h.value for h in at.subheader]
        self.assertLess(headings.index('运行 Monte Carlo'), headings.index('计算结果与 MC 绘图'))
        self.assertLess(headings.index('计算结果与 MC 绘图'), headings.index('DTG 与星流关联'))
        labels = ['文献成员交叉匹配', 'DTG 3σ 相容度', '星流轨迹匹配']
        self.assertEqual([[t.label for t in group.tabs] for group in at.get('tab_container') if group.tabs[0].label == labels[0]], [labels])
        self.assertTrue(at.button(key='stream_track_compute').disabled)
        at.session_state['_memory_result'] = synthetic_result()
        at.session_state['_memory_view'] = True
        at.run()
        self.assertFalse(at.exception)
        for key in ('literature_membership_members_query', 'literature_compatibility_compat_evaluate', 'stream_track_compute'):
            self.assertFalse(at.button(key=key).disabled)

    def test_physical_offsets_color_only_the_exceeding_values(self):
        from sdw.streams.catalogue import load_catalogue
        from sdw.streams.ui import DISTANCE_COL, RV_COL, TANGENTIAL_COL
        result = fixtures.ServiceTests().result()
        frame = result['samples']['custom']
        frame['ra'], frame['dec'], frame['distance'], frame['rv'] = 0., 0., 5., 0.
        result['config']['target'].update(ra=0., dec=0.)
        candidates = []
        for label, distance, pmra, rv in [('over', 2., 30., 41.), ('edge', 4., 0., -40.), ('missing', None, None, None)]:
            c = fixtures.candidate(fixtures.nodes(ra=(0.,), dec=(0.,)))
            c['track'] = dict(load_catalogue()['tracks'][0], track_id=label)
            for key, value in dict(distance=distance, pmra=pmra, pmdec=0., rv=rv).items():
                c['local'][key]['value'] = value
            candidates.append(c)
        with patch('sdw.streams.service.candidate_tracks', return_value=candidates):
            evaluate_result(result)
        script = "import streamlit as st\nfrom sdw.streams.ui import result_panel\nresult_panel(st.session_state['result'])"
        at = AppTest.from_string(script, default_timeout=30)
        at.session_state['result'] = result
        at.run()
        self.assertFalse(at.exception)
        summary, dims, vectors = at.dataframe[:3]
        def red_cells(table):
            css = table.proto.styler.styles
            self.assertIn('color: #C62828', css)
            return {(int(row), table.value.columns[int(column)]) for row, column in re.findall(r'row(\d+)_col(\d+)', css)}
        self.assertEqual(summary.value['Track version'].tolist(), ['over', 'edge', 'missing'])
        self.assertEqual(red_cells(summary), {(0, col) for col in [DISTANCE_COL, RV_COL, TANGENTIAL_COL, 'distance Δ [kpc]']})
        self.assertEqual(set(summary.value.loc[2, [DISTANCE_COL, RV_COL, TANGENTIAL_COL]]), {'—'})
        self.assertEqual(red_cells(dims), {(i, '差值MC') for i, key in enumerate(dims.value['变量']) if key in ['rv', 'distance']})
        self.assertEqual(red_cells(vectors), {(i, 'MC') for i, key in enumerate(vectors.value['变量']) if key == '切向速度矢量差'})


if __name__=='__main__':unittest.main()
