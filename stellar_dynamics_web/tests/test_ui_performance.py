"""Bounded caches, lazy data transfer and exact result/download preservation."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import zipfile
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from sdw.paths import APP,RUNTIME
from sdw.common import write_json,read_json
from sdw.ui_helpers import cached_run,clear_view_cache,cached_rv_figure,prepare_bundle,manifest,tail_text
from sdw.storage import load_run
from sdw.memory_exports import sample_csv_bytes
from sdw.rv import record,normalize_time
import streamlit.file_util as file_util
file_util.get_streamlit_file_path=lambda *parts:str(RUNTIME.joinpath('streamlit',*parts))
from streamlit.testing.v1 import AppTest
from streamlit.runtime.forward_msg_queue import ForwardMsgQueue


def fixture(path,large=False):
    path.mkdir(exist_ok=True)
    config=dict(run_id=path.name,target=dict(source_id='5853498713190525697',data_mode='synthetic'),config_fingerprint='fixture')
    if large:config['raw_payload']=[dict(id=str(i),fields='public synthetic fixture '*20) for i in range(1200)]
    write_json(path/'config.json',config)
    write_json(path/'status.json',dict(state='complete',fraction=1,message='synthetic UI fixture only'))
    frame=pd.DataFrame(dict(sample_id=[30,10,20],source_id=['5853498713190525697']*3,E=[-200000.,-150000.,-100000.],jphi=[1000.,2000.,3000.],jz=[1.,4.,9.]))
    frame.to_parquet(path/'5853498713190525697_samples_fixture.parquet',index=False)
    return frame


class UICacheTests(unittest.TestCase):
    def test_one_run_is_reused_and_file_changes_invalidate_it(self):
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            path=Path(tmp);first=path/'first';second=path/'second'
            expected=fixture(first);fixture(second)
            state={}
            with patch('sdw.storage.load_run',wraps=load_run) as reader:
                result=cached_run(state,first)
                for _ in range(20):self.assertIs(cached_run(state,first),result)
                self.assertEqual(reader.call_count,1)
                pd.testing.assert_frame_equal(result['samples']['fixture'],expected)
                write_json(first/'status.json',dict(state='complete',fraction=1,message='updated fixture'))
                self.assertEqual(cached_run(state,first)['status']['message'],'updated fixture')
                self.assertEqual(reader.call_count,2)
                cached_run(state,second)
                self.assertEqual(reader.call_count,3)
            self.assertEqual(list(state),['_viewed_run_cache'])
            self.assertEqual(state['_viewed_run_cache']['result']['path'],second)
            clear_view_cache(state);self.assertEqual(state,{})
    def test_rv_chart_cache_uses_plotted_values_and_does_not_accumulate(self):
        row=record('T','fixture','star','1',10,1,time_info=normalize_time(60310,'mjd','utc'))
        from sdw.plots import rv_series
        state={}
        with patch('sdw.plots.rv_series',wraps=rv_series) as builder:
            first=cached_rv_figure(state,[row],'MJD UTC','mjd')
            row['raw']={'unplotted_metadata':['fixture']*1000}
            self.assertIs(cached_rv_figure(state,[row],'MJD UTC','mjd'),first)
            self.assertEqual(builder.call_count,1)
            row['rv']=12.
            second=cached_rv_figure(state,[row],'MJD UTC','mjd')
            self.assertEqual(list(second.data[0].y),[12.])
            self.assertEqual(builder.call_count,2)
        self.assertEqual(list(state),['_rv_chart_cache'])
    def test_streamed_zip_is_reusable_and_exact_and_excludes_temporary_files(self):
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            path=Path(tmp);fixture(path)
            (path/'ignore.tmp').write_text('not a scientific output')
            before={p.name:p.read_bytes() for p in path.iterdir()}
            first=prepare_bundle(path);second=prepare_bundle(path)
            self.assertEqual(first,second)
            self.assertFalse(any(isinstance(v,bytes) for v in first.values()))
            with zipfile.ZipFile(first['path']) as archive:
                self.assertNotIn('ignore.tmp',archive.namelist())
                for name in archive.namelist():self.assertEqual(archive.read(name),before[name])
            self.assertEqual({p.name:p.read_bytes() for p in path.iterdir()},before)
            (path/'new_figure.html').write_text('synthetic exported figure')
            self.assertNotEqual(first['revision'],manifest(path))
            updated=prepare_bundle(path)
            self.assertNotEqual(first['path'],updated['path'])
            with zipfile.ZipFile(updated['path']) as archive:self.assertIn('new_figure.html',archive.namelist())
            for entry in (first,updated):Path(entry['path']).unlink()
    def test_log_tail_reads_only_a_bounded_suffix(self):
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            p=Path(tmp)/'run.log';p.write_text('x'*2_000_000+'\n最后一行\n')
            result=tail_text(p,128)
            self.assertLessEqual(len(result),128)
            self.assertTrue(result.endswith('最后一行\n'))


class UITransferTests(unittest.TestCase):
    def test_hidden_json_downloads_and_reloads_are_not_eager(self):
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            path=Path(tmp);expected=fixture(path,large=True)
            at=AppTest.from_file(str(APP/'app.py'),default_timeout=30)
            at.session_state['view_run']=str(path)
            with patch('sdw.storage.load_run',wraps=load_run) as reader,patch('sdw.storage.zip_run') as eager_zip,\
                 patch('sdw.ui_results.sample_csv_bytes',wraps=sample_csv_bytes) as csv,\
                 patch('sdw.rv.query_surveys') as query,patch('sdw.storage.start_job') as mc:
                at.run();self.assertEqual(len(at.exception),0)
                dtg = next(tab for tab in at.tabs if tab.label == "DTG 3σ 相容度")
                crossmatch = next(tab for tab in at.tabs if tab.label == "文献成员交叉匹配")
                self.assertIn("单项文件下载", [panel.label for panel in dtg.expander])
                self.assertNotIn("单项文件下载", [panel.label for panel in crossmatch.expander])
                self.assertNotIn("已接入目录与覆盖范围", [panel.label for panel in crossmatch.expander])
                self.assertEqual(len(at.get('json')),0)
                self.assertEqual([d.proto.label for d in at.get('download_button')],['将MC结果保存为CSV'])
                for _ in range(3):at.run()
                self.assertEqual(reader.call_count,1)
                at.radio(key='mc_plot_kind').set_value('scatter').run()
                self.assertEqual(reader.call_count,1)
                csv.assert_called_once()
                eager_zip.assert_not_called();query.assert_not_called();mc.assert_not_called()
                next(b for b in at.button if b.label=='查看所选内容').click().run()
                self.assertEqual(len(at.get('json')),1)
                self.assertFalse(at.get('json')[0].proto.expanded)
                at.run();self.assertEqual(len(at.get('json')),0)
                next(b for b in at.button if b.label=='准备整次运行 ZIP').click().run()
                self.assertTrue(any(d.proto.label=='下载整次运行 ZIP' for d in at.get('download_button')))
                prepared=at.session_state['_prepared_zip']
                self.assertTrue(Path(prepared['path']).exists())
                next(b for b in at.button if b.label=='释放当前结果视图').click().run()
                self.assertIsNone(at.session_state['view_run'])
                self.assertNotIn('_viewed_run_cache',at.session_state)
                pd.testing.assert_frame_equal(pd.read_parquet(path/'5853498713190525697_samples_fixture.parquet'),expected)
                Path(prepared['path']).unlink()
                self.assertEqual(len(at.exception),0)
    def test_idle_page_has_no_polling_timer_and_active_job_does(self):
        messages=[];original=ForwardMsgQueue.enqueue
        def capture(queue,msg):
            if msg.WhichOneof('type')=='auto_rerun':messages.append(msg.auto_rerun.interval)
            return original(queue,msg)
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp,patch.object(ForwardMsgQueue,'enqueue',capture),\
             patch('sdw.storage.current_job',return_value=None):
            path=Path(tmp);fixture(path)
            at=AppTest.from_file(str(APP/'app.py'),default_timeout=30).run()
            self.assertEqual(messages,[])
            write_json(path/'status.json',dict(state='running',fraction=.5,message='synthetic progress fixture; no computation'))
            at.session_state['active_run']=str(path)
            at.run();self.assertIn(2.,messages)
            self.assertEqual(len(at.exception),0)


if __name__=='__main__':unittest.main()
