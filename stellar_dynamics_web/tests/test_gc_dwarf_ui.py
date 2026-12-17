"""Synthetic targets exercise the real catalogue and the real pure MC engine."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import copy
import io
import tempfile
import unittest
from unittest.mock import patch
import zipfile
import pandas as pd
import streamlit.file_util as file_util
from streamlit.testing.v1 import AppTest
from sdw.paths import RUNTIME,APP
from sdw.gc_dwarf.service import create_observation_result,load_observation_result,evaluate_result
from sdw.gc_dwarf.observations import draw_observations
from sdw.gc_dwarf.engine import sample_digest
from sdw.gc_dwarf import ui
from tests.test_gc_dwarf import target,obj,samples
from sdw.distance_models import normal_distance
file_util.get_streamlit_file_path=lambda *parts:str(RUNTIME.joinpath('streamlit',*parts))


def config():
    o=obj('NGC 104')
    return dict(target=target(o),branches=[normal_distance(o['distance'],.03)],final_rv=None,
                n_samples=10000,seed=12,missing_correlations='error')


def button(at,label):return next(b for b in at.button if b.label==label)


class GCUIAndExportsTests(unittest.TestCase):
    def test_main_page_results_precede_dtg_and_gc_entry_is_always_visible(self):
        from tests.test_memory_results import synthetic_result
        at=AppTest.from_file(str(APP/'app.py'),default_timeout=30)
        with patch('sdw.gc_dwarf.ui.evaluate_result') as compute,patch('sdw.gc_dwarf.observations.draw_observations') as sample:
            at.run();self.assertFalse(at.exception)
            headings=[h.value for h in at.subheader]
            title='球状星团（GC）与银河系矮星系候选关联'
            self.assertEqual(headings.count(title),1)
            self.assertLess(headings.index('计算结果与 MC 绘图'),headings.index('文献成员查询 · DTG / 星流'))
            self.assertTrue(at.button(key='gc_existing_compute').disabled)
            extra=next(e for e in at.expander if e.label=='GC／矮星系：仅观测量分析（可无 RV）')
            self.assertTrue(extra.proto.expanded)
            at.session_state['_memory_result']=synthetic_result();at.session_state['_memory_view']=True
            at.run();self.assertFalse(at.exception)
            headings=[h.value for h in at.subheader]
            self.assertEqual(headings.count(title),1)
            self.assertLess(headings.index('计算结果与 MC 绘图'),headings.index('DTG · 3σ 相容度'))
            self.assertLess(headings.index('计算结果与 MC 绘图'),headings.index('文献成员查询 · DTG / 星流'))
            self.assertFalse(at.button(key='gc_existing_compute').disabled)
            extra=next(e for e in at.expander if e.label=='GC／矮星系：仅观测量分析（可无 RV）')
            self.assertFalse(extra.proto.expanded)
            compute.assert_not_called();sample.assert_not_called()

    def test_partial_observation_explicit_trigger_plot_and_stale(self):
        script="""
import streamlit as st
from sdw.gc_dwarf.ui import observation_panel
observation_panel(st.session_state['test_config'],persistent=False)
"""
        at=AppTest.from_string(script,default_timeout=30);at.session_state['test_config']=config()
        with patch('sdw.gc_dwarf.observations.draw_observations',wraps=draw_observations) as sampler:
            at.run();self.assertFalse(at.exception);sampler.assert_not_called()
            button(at,'生成观测 MC 并计算 GC／矮星系关联').click().run()
            self.assertFalse(at.exception);sampler.assert_called_once()
            result=at.session_state['_gc_observation_result'];evaluation=result['gc_dwarf']
            digest=sample_digest(result['samples']['custom'])
            self.assertTrue(result['samples']['custom'].rv.isna().all())
            self.assertTrue(any('对象' in table.value and table.value['对象'].eq('NGC 104').any() for table in at.dataframe))
            self.assertIsNone(evaluation['branches'][0]['details'][0]['dimensions']['rv']['value'])
            with patch('sdw.gc_dwarf.ui.evaluate_result',side_effect=AssertionError('reran science')):
                button(at,'绘制此候选的观测量分布').click().run()
                self.assertFalse(at.exception)
                next(s for s in at.selectbox if s.label=='候选排序').select('RV').run()
                button(at,'准备候选图形 HTML').click().run()
                button(at,'准备观测与关联完整 ZIP').click().run()
                self.assertFalse(at.exception)
            sampler.assert_called_once();self.assertEqual(digest,sample_digest(result['samples']['custom']))
            z=zipfile.ZipFile(io.BytesIO(at.session_state['_gc_observation_all_zip'][1]))
            self.assertEqual(sum(name.endswith('.parquet') for name in z.namelist()),1)
            self.assertTrue(any('/figures/' in n for n in z.namelist()))
            c=copy.deepcopy(config());c['seed']+=1;at.session_state['test_config']=c;at.run()
            self.assertTrue(any('不对应当前' in warning.value for warning in at.warning))
            sampler.assert_called_once()
    def test_existing_samples_no_resampling_no_dynamics(self):
        script="""
import streamlit as st
from sdw.gc_dwarf.ui import results_panel
results_panel(st.session_state['test_result'])
"""
        c=config();frame=samples(obj('NGC 104'))
        result=dict(persistent=False,run_id='synthetic-existing',config=c,samples={'custom':frame})
        at=AppTest.from_string(script,default_timeout=30);at.session_state['test_result']=result
        digest=sample_digest(frame)
        with patch('sdw.gc_dwarf.observations.draw_observations',side_effect=AssertionError('new samples')),\
             patch('sdw.gc_dwarf.ui.evaluate_result',wraps=evaluate_result) as compute:
            at.run();self.assertFalse(at.exception);compute.assert_not_called()
            button(at,'使用已有 MC 计算 GC／矮星系候选关联').click().run()
            self.assertFalse(at.exception);compute.assert_called_once()
            button(at,'绘制此候选的观测量分布').click().run()
            next(s for s in at.selectbox if s.label=='展开候选对象').select(obj('SMC')['id']).run()
            self.assertFalse(at.exception);compute.assert_called_once()
        self.assertEqual(digest,sample_digest(frame))
    def test_saved_observable_reload_and_seed_matches_main_worker(self):
        from sdw.common import fingerprint
        from sdw.sampling import generate_samples
        import numpy as np
        c=config();c['final_rv']=dict(value=-17.45,error=.16)
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            with patch('sdw.paths.APP',Path(tmp)):
                result=create_observation_result(c,persistent=True)
                restored=load_observation_result(result['path'])
                pd.testing.assert_frame_equal(restored['samples']['custom'],result['samples']['custom'])
                self.assertEqual(restored['gc_dwarf']['upstream_sample_digests'],result['gc_dwarf']['upstream_sample_digests'])
                branch_seed=np.random.SeedSequence([c['seed'],int(fingerprint('custom')[:8],16)]).generate_state(1).item()
                expected,_=generate_samples(c['target'],c['branches'][0],c['final_rv'],n=10000,seed=branch_seed)
                for key in ['sample_id','distance','pmra','pmdec','rv']:np.testing.assert_array_equal(expected[key],result['samples']['custom'][key])
    def test_existing_ram_bundle_includes_new_result_and_retains_old_outputs(self):
        from sdw.memory_exports import bundle,revision
        from tests.test_memory_results import synthetic_result
        result=synthetic_result();old=revision(result);evaluate_result(result)
        self.assertNotEqual(old,revision(result))
        z=zipfile.ZipFile(io.BytesIO(bundle(result)))
        self.assertIn('config.json',z.namelist());self.assertIn('summary_all.csv',z.namelist())
        self.assertIn('gc_dwarf/latest.json',z.namelist())
        self.assertTrue(any(n.startswith('gc_dwarf/') and n.endswith('/details.json') for n in z.namelist()))


if __name__=='__main__':unittest.main()
