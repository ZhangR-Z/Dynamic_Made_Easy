import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from sdw.paths import APP,RUNTIME,RUNS
from sdw.common import read_json,fingerprint,write_json
from sdw.storage import summarize
from sdw.distances import custom_distance, gaia_distance, quantile_distance
from sdw.potentials import model_spec,SOLAR
from sdw.plots import candidates
from sdw.expressions import field_plot_label
from sdw.rv import custom_rv, gaia_main, record
import unittest
from unittest.mock import patch
import tempfile
import numpy as np
import pandas as pd
import time
import streamlit.file_util as file_util
file_util.get_streamlit_file_path=lambda *parts: str(RUNTIME.joinpath("streamlit",*parts))
from streamlit.testing.v1 import AppTest


def get_label(collection,label):
    return next(x for x in collection if x.label==label)


class AppTests(unittest.TestCase):
    def setUp(self):
        # All catalogue responses in UI tests are explicitly synthetic fixtures.
        self.external_patch=patch("sdw.distances.external_distances",side_effect=self.empty_distances)
        self.external_query=self.external_patch.start()
        self.link_patch=patch("sdw.catalogs.dr3_links",return_value=dict(status="no_match",rows=[]))
        self.link_query=self.link_patch.start()
        self.addCleanup(self.external_patch.stop)
        self.addCleanup(self.link_patch.stop)
    @staticmethod
    def empty_distances(sid,bj_type="geometric",*args,**kwargs):
        kinds=["geometric","photogeometric"] if bj_type=="both" else [bj_type]
        return [dict(key="bj2021_geo" if kind=="geometric" else "bj2021_photogeo",label="fixture BJ "+kind,status="no_match") for kind in kinds]+[dict(key="starhorse",label="fixture SH",status="no_match")]
    @staticmethod
    def catalog_fixture(sid,bj_type="geometric",*args,**kwargs):
        kinds=["geometric","photogeometric"] if bj_type=="both" else [bj_type]
        records=[]
        for kind in kinds:
            records.append(quantile_distance("bj2021_geo" if kind=="geometric" else "bj2021_photogeo","fixture BJ "+kind,
                                             *([.8,1.,1.4] if kind=="geometric" else [.95,1.2,1.6]),release="synthetic"))
        return records+[quantile_distance("starhorse","fixture StarHorse",.9,1.1,1.3,release="synthetic")]
    def app(self):
        at=AppTest.from_file(str(APP/"app.py"),default_timeout=30)
        return at.run()
    def inject_target(self,at,release="DR3"):
        t=read_json(APP/"examples/target_template.json")
        if release=="DR4":
            t.update(release="DR4",ref_epoch=2017.5,tentative_parallax_bias=-.02)
        at.selectbox(key="query_mode").select("Gaia source ID").run()
        at.selectbox(key="query_release").select(release)
        at.text_input(key="query_sid").set_value(t["source_id"])
        at.run()
        at.session_state["target"]=t
        at.session_state["target_revision"]=fingerprint(t)
        at.session_state["target_query_signature"]=fingerprint({"release":release,"mode":"Gaia source ID","sid":t["source_id"]})
        return at.run()
    def test_initial_and_explicit_adoption(self):
        at=self.app()
        self.assertEqual(len(at.exception),0)
        self.assertTrue(get_label(at.button,"运行并保存 MC").disabled)
        at=self.inject_target(at)
        self.assertEqual(len(at.exception),0)
        self.assertTrue(get_label(at.button,"运行并保存 MC").disabled)
        get_label(at.selectbox,"距离来源").select("用户自定义").run()
        get_label(at.button,"明确采用当前 RV").click().run()
        self.assertEqual(len(at.exception),0)
        self.assertFalse(get_label(at.button,"运行并保存 MC").disabled)
        # Changing the draft RV selection invalidates adoption without starting a task.
        get_label(at.selectbox,"最终 RV 选择方法").select("采用用户自定义值").run()
        self.assertTrue(get_label(at.button,"运行并保存 MC").disabled)
    def test_coordinate_forms_send_degrees_only_when_query_is_clicked(self):
        at=self.app()
        self.assertEqual(at.selectbox(key="query_mode").value,"坐标")
        self.assertIn("时分秒",at.text_input(key="query_ra").label)
        self.assertIn("度分秒",at.text_input(key="query_dec").label)
        self.assertFalse(any(w.label.startswith(("RA","Dec")) for w in at.number_input))
        with patch("sdw.catalogs.search_gaia",return_value=dict(rows=[])) as query,patch("sdw.storage.start_job") as compute:
            for ra,dec,expected_ra,expected_dec in [("12:19:35.934","-12:19:35.934",184.899725,-12.326648333333334),
                                                   ("12 19 35.934","-12 19 35.934",184.899725,-12.326648333333334),
                                                   ("180.25","30.5",180.25,30.5)]:
                previous=query.call_count
                at.text_input(key="query_ra").set_value(ra)
                at.text_input(key="query_dec").set_value(dec).run()
                self.assertEqual(query.call_count,previous)
                get_label(at.button,"查询并预览").click().run()
                self.assertEqual(query.call_count,previous+1)
                self.assertAlmostEqual(query.call_args.kwargs["ra"],expected_ra,places=11)
                self.assertAlmostEqual(query.call_args.kwargs["dec"],expected_dec,places=11)
                self.assertEqual(query.call_args.kwargs["radius"],2.)
                self.assertEqual(query.call_args.kwargs["epoch"],2017.5)
            compute.assert_not_called()
        self.assertEqual(len(at.exception),0)
    def test_invalid_coordinate_input_does_not_query(self):
        at=self.app()
        with patch("sdw.catalogs.search_gaia") as query,patch("sdw.storage.start_job") as compute:
            for ra,dec in [("12:60:00","30"),("12 19 35.934","-90:00:01"),("12:","")]:
                at.text_input(key="query_ra").set_value(ra)
                at.text_input(key="query_dec").set_value(dec).run()
                self.assertEqual(len(at.exception),0)
                get_label(at.button,"查询并预览").click().run()
                self.assertGreater(len(at.error),0)
                self.assertTrue(get_label(at.button,"运行并保存 MC").disabled)
            query.assert_not_called();compute.assert_not_called()
        self.assertEqual(len(at.exception),0)
    def test_rv_labels_time_examples_and_custom_no_time(self):
        at=self.inject_target(self.app())
        self.assertIn("自定义RV",[e.label for e in at.expander])
        self.assertIn("交叉匹配半径 [arcsec]",[e.label for e in at.number_input])
        self.assertEqual(at.number_input(key="user_rv").label,"RV [km/s]")
        self.assertEqual(at.number_input(key="user_rv_error").label,"RV error [km/s]")
        at.selectbox(key="user_time_format").select("jd").run()
        at.selectbox(key="user_time_scale").select("tt").run()
        self.assertTrue(any("2460310.500800" in c.value for c in at.caption))
        get_label(at.selectbox,"最终 RV 选择方法").select("采用用户自定义值").run()
        at.number_input(key="user_rv").set_value(42.).run()
        get_label(at.button,"明确采用当前 RV").click().run()
        self.assertEqual(at.session_state["final_rv"]["value"],42.)
        self.assertIsNone(at.session_state["final_rv"]["records"][0]["time_mjd_utc"])
        self.assertEqual(len(at.exception),0)
    def test_repeat_rv_plot_and_time_display_do_not_requery_or_compute(self):
        import json
        at=self.inject_target(self.app())
        rows=[custom_rv(10.,1.,60310.),custom_rv(20.,2.,60311.),custom_rv(30.,3.)]
        for i,row in enumerate(rows):
            row["observation_id"]=f"fixture:{i}"
            row["record_id"]=fingerprint(row)[:20]
        at.session_state["rv_queries"]={"LAMOST":dict(status="ok",records=rows)}
        at.run()
        charts=at.get("plotly_chart")
        self.assertEqual(len(charts),1)
        graph=json.loads(charts[0].proto.spec)
        self.assertEqual(graph["data"][0]["y"],[10.,20.])
        self.assertEqual(graph["layout"]["xaxis"]["title"]["text"],"观测时间 [BJD TDB]")
        numeric=graph["data"][0]["x"]
        self.assertTrue(all(2460310.<value<2460312. for value in numeric))
        with patch("sdw.rv.query_surveys") as query,patch("sdw.storage.start_job") as compute:
            at.radio(key="rv_unified_display").set_value("calendar").run()
            graph=json.loads(at.get("plotly_chart")[0].proto.spec)
            self.assertEqual(graph["layout"]["xaxis"]["title"]["text"],"质心到达时间 [TDB]")
            self.assertTrue(all("T" in value for value in graph["data"][0]["x"]))
            self.assertEqual(graph["data"][0]["error_y"]["array"],[1.,2.])
            query.assert_not_called();compute.assert_not_called()
        self.assertEqual(len(at.exception),0)
    def test_rv_default_gaia_manual_selection_and_mean_visibility(self):
        at=self.inject_target(self.app())
        target=at.session_state["target"]
        gaia=gaia_main(target)[0]
        other=record('LAMOST','DR12 v2.0','fixture','visit:1',52.,2.)
        at.session_state["rv_queries"]={'LAMOST':dict(status='ok',records=[other]),'Gaia':dict(status='ok',records=[gaia])}
        with patch('sdw.rv.query_surveys') as query,patch('sdw.storage.start_job') as compute:
            at.run()
            self.assertEqual(get_label(at.selectbox,'采用的记录').value,gaia['record_id'])
            self.assertNotIn('平均方法',[x.label for x in at.selectbox])
            self.assertNotIn('平均与采用要求通过当前质量筛选',[x.label for x in at.checkbox])
            table=next(d.value for d in at.dataframe if '原时间' in d.value.columns)
            self.assertTrue(all(isinstance(value,str) for value in table['原时间']))
            key=get_label(at.selectbox,'采用的记录').key
            for value in [other['record_id'],gaia['record_id'],other['record_id'],gaia['record_id'],other['record_id']]:
                get_label(at.selectbox,'采用的记录').select(value).run()
                self.assertEqual(get_label(at.selectbox,'采用的记录').value,value)
                self.assertEqual(get_label(at.selectbox,'采用的记录').key,key)
            at.session_state['rv_queries']={'Gaia':dict(status='ok',records=[gaia]),'LAMOST':dict(status='ok',records=[other])}
            at.run()
            self.assertEqual(get_label(at.selectbox,'采用的记录').value,other['record_id'])
            get_label(at.button,'明确采用当前 RV').click().run()
            self.assertEqual(at.session_state['final_rv']['value'],52.)
            self.assertIsNone(at.session_state['final_rv']['weighting'])
            self.assertTrue(any("RV测量弥散=None km/s；χ²/dof=None。误差相互独立" in c.value for c in at.caption))
            at.checkbox(key='mc_random_seed').uncheck().run()
            at.number_input(key='mc_seed').set_value(99).run()
            self.assertEqual(get_label(at.selectbox,'采用的记录').value,other['record_id'])
            for method in ['全部独立有效测量平均','勾选部分测量平均']:
                get_label(at.selectbox,'最终 RV 选择方法').select(method).run()
                self.assertIn('平均方法',[x.label for x in at.selectbox])
            get_label(at.selectbox,'最终 RV 选择方法').select('采用用户自定义值').run()
            self.assertNotIn('平均方法',[x.label for x in at.selectbox])
            query.assert_not_called();compute.assert_not_called()
        self.assertEqual(len(at.exception),0)
    def test_survey_rv_average_uses_only_independent_measurements_from_selected_survey(self):
        at = self.inject_target(self.app())
        gaia = gaia_main(at.session_state["target"])[0]
        first = record("LAMOST", "DR12 MRS", "fixture", "visit:1", 20., 1.)
        second = record("LAMOST", "DR12 MRS", "fixture", "visit:2", 26., 2.)
        coadd = record("LAMOST", "DR12 MRS", "fixture", "coadd", 100., 1., kind="combined")
        failed = record("LAMOST", "DR12 MRS", "fixture", "flagged", 200., 1., quality_ok=False)
        desi = record("DESI", "DR1 MWS", "fixture", "coadd", 150., 1., quality_ok=False)
        at.session_state["rv_queries"] = {
            "Gaia": {"status": "ok", "records": [gaia]},
            "LAMOST": {"status": "ok", "records": [first, second, first, coadd, failed]},
            "DESI": {"status": "ok", "records": [desi]},
            "GALAH": {"status": "no_match", "records": []},
        }
        with patch("sdw.rv.query_surveys") as query, patch("sdw.storage.start_job") as compute:
            at.run()
            self.assertNotIn("参与平均的巡天项目", [widget.label for widget in at.selectbox])
            at.selectbox(key="rv_adopt_method").select("某一巡天项目测量值平均").run()
            self.assertEqual(at.selectbox(key="rv_average_survey").options, ["Gaia", "LAMOST", "DESI"])
            self.assertTrue(get_label(at.button, "明确采用当前 RV").disabled)
            at.selectbox(key="rv_average_survey").select("LAMOST").run()
            for weighting, value, error in [
                ("arithmetic", 23., np.sqrt(5.) / 2),
                ("inverse_variance", 21.2, 1 / np.sqrt(1.25)),
            ]:
                at.selectbox(key="rv_average_weighting").select(weighting)
                get_label(at.button, "明确采用当前 RV").click().run()
                final = at.session_state["final_rv"]
                self.assertEqual((final["method"], final["survey"], final["weighting"]), ("survey", "LAMOST", weighting))
                self.assertEqual(final["record_ids"], [first["record_id"], second["record_id"]])
                self.assertAlmostEqual(final["value"], value)
                self.assertAlmostEqual(final["error"], error)
                diagnostics = f"RV测量弥散={final['scatter_kms']} km/s；χ²/dof={final['reduced_chi2']}。"
                self.assertTrue(any(c.value.startswith(diagnostics + "误差相互独立") for c in at.caption))
            at.selectbox(key="rv_average_survey").select("DESI").run()
            self.assertTrue(get_label(at.button, "明确采用当前 RV").disabled)
            self.assertTrue(any("RV 选择设置已改变" in warning.value for warning in at.warning))
            query.assert_not_called()
            compute.assert_not_called()
        self.assertEqual(len(at.exception),0)
    def test_rv_snr_and_common_bjd_axis_preserve_unknown_galah_times(self):
        import json
        from sdw.rv import normalize_time
        at=self.inject_target(self.app(),release="DR4")
        target=at.session_state["target"]
        epochs=[record("Gaia","DR4",target["source_id"],"epoch:"+str(i),v,2.,
                       time_info=normalize_time(2460310.5+i,"jd","tcb","barycentric"),raw={"expected_sig_to_noise":50.+i}) for i,v in enumerate([10.,20.])]
        ground=record("LAMOST","synthetic LRS",target["source_id"],"visit",30.,3.,time_info=normalize_time(60310.),raw={"snrg":40.})
        galah=record("GALAH","DR3",target["source_id"],"unknown-scale",40.,4.,time_info=normalize_time(60310.,"mjd","unknown"),raw={"snrc3iraf":60.})
        at.session_state["rv_queries"]={"Gaia":dict(status="ok",epoch_status="ok",products=[dict(cache_used=True)],records=gaia_main(target)+epochs),
                                         "LAMOST":dict(status="ok",records=[ground]),"GALAH":dict(status="ok",records=[galah])}
        with patch("sdw.rv.query_surveys") as query,patch("sdw.storage.start_job") as compute:
            at.run()
            self.assertNotIn("RV 时间序列显示",[w.label for w in at.selectbox])
            self.assertEqual(at.radio(key="rv_unified_display").value,"bjd")
            self.assertTrue(any("RVS 多历元 2 条" in c.value and "缓存" in c.value for c in at.caption))
            graph=json.loads(at.get("plotly_chart")[0].proto.spec)
            by_survey={trace["name"]:trace for trace in graph["data"]}
            self.assertEqual(by_survey["Gaia"]["y"],[10.,20.])
            from astropy.time import Time
            np.testing.assert_allclose(by_survey["Gaia"]["x"],Time([2460310.5,2460311.5],format="jd",scale="tcb").tdb.jd,rtol=0,atol=1e-9)
            self.assertEqual(by_survey["Gaia"].get("xaxis","x"),by_survey["LAMOST"].get("xaxis","x"))
            self.assertNotIn("xaxis2",graph["layout"])
            self.assertNotIn("GALAH",by_survey)
            self.assertIn("BJD TDB",graph["layout"]["xaxis"]["title"]["text"])
            rv_table=next(d for d in at.dataframe if "光谱SNR" in d.value.columns)
            quality_help=json.loads(rv_table.proto.columns)["质量通过"]["help"]
            for flag in ["rv_validity_flag", "rv_br_flag", "Flagsp"]:
                self.assertIn(flag,quality_help)
            self.assertNotIn("rvs_warn",quality_help)
            table=rv_table.value
            self.assertEqual(table.loc[table["巡天"]=="LAMOST","光谱SNR"].tolist(),[40.])
            self.assertEqual(table.loc[table["巡天"]=="GALAH","时间转换状态"].tolist(),["scale_required"])
            self.assertTrue(table.loc[table["巡天"]=="GALAH","BJD_TDB"].isna().all())
            self.assertTrue(any("GALAH MJDlocal 保持未确认" in info.value for info in at.info))
            with patch("sdw.rv_time.unified_time") as convert:
                at.radio(key="rv_unified_display").set_value("calendar").run()
                graph=json.loads(at.get("plotly_chart")[0].proto.spec)
                self.assertEqual(len(graph["data"]),2)
                self.assertEqual(graph["layout"]["xaxis"]["type"],"date")
                self.assertIn("TDB",graph["layout"]["xaxis"]["title"]["text"])
                at.radio(key="rv_unified_display").set_value("bjd").run()
                convert.assert_not_called()
            updated=at.session_state["rv_queries"]
            updated["Gaia"]["epoch_status"]="partial"
            at.session_state["rv_queries"]=updated
            at.run()
            self.assertTrue(any("部分或全部多历元产品未取得" in w.value for w in at.warning))
            self.assertEqual(len(json.loads(at.get("plotly_chart")[0].proto.spec)["data"]),2)
            query.assert_not_called();compute.assert_not_called()
        self.assertEqual(len(at.exception),0)
    def test_histogram_single_axis_scatter_expressions_and_energy_scale(self):
        import json
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            path=Path(tmp)
            target=read_json(APP/'examples/target_template.json')
            write_json(path/'config.json',dict(run_id=path.name,target=target,config_fingerprint='synthetic plot fixture'))
            write_json(path/'status.json',dict(state='complete',fraction=1,message='synthetic plot fixture only'))
            frame=pd.DataFrame(dict(sample_id=[20,10,30],source_id=[target['source_id']]*3,
                                    E=[-200000.,-150000.,-100000.],jphi=[1000.,2000.,3000.],jr=[3.,4.,5.],jz=[1.,4.,0.],R=[8.,8.1,8.2]))
            filename=path/(target['source_id']+'_samples_fixture.parquet')
            frame.to_parquet(filename,index=False)
            summary_file=path/(target['source_id']+'_summary_fixture.csv')
            summarize(frame,'fixture').to_csv(summary_file,index=False)
            summary_bytes=summary_file.read_bytes()
            at=self.app();at.session_state['view_run']=str(path)
            with patch('sdw.storage.start_job') as compute,patch('sdw.rv.query_surveys') as rvquery,patch('sdw.catalogs.search_gaia') as gaiaquery:
                at.run()
                self.assertTrue(any(d.proto.label=="将MC结果保存为CSV" for d in at.get("download_button")))
                prepared = at.session_state["_prepared_sample_csv"]
                self.assertEqual(prepared["filename"], target["source_id"]+"_samples_fixture.csv")
                self.assertEqual(prepared["data"].splitlines()[0], b"E,jphi,jr,jz,R")
                self.assertTrue(prepared["data"].splitlines()[1].startswith(b"-200000.0,"))
                self.assertNotIn('比较 / 绘图距离分支',[x.label for x in at.multiselect])
                shown=next(table.value for table in at.dataframe if 'variable' in table.value.columns)
                self.assertEqual(shown.columns[:5].tolist(),['variable','p50','error_minus','error_plus','error'])
                self.assertNotIn('interval',shown)
                self.assertNotIn('Y 可搜索字段',[x.label for x in at.selectbox])
                self.assertNotIn('或输入 Y 变量名 / 表达式',[x.label for x in at.text_input])
                self.assertEqual(at.selectbox(key='plot_x_field').options,[field_plot_label(k) for k in ['E','jphi','jr','jz','R']])
                self.assertEqual(at.text_input(key='plot_x_expression').proto.placeholder,'jphi/(jr+jz+abs(jphi))')
                get_label(at.button,'使用保存的样本生成图形').click().run()
                self.assertIsNone(at.session_state['last_plot']['y'])
                fig=at.session_state['last_plot']['fig']
                self.assertIn('10^5 (km/s)^2',fig.layout.xaxis.title.text)
                self.assertAlmostEqual(fig.layout.shapes[1].x0,-1.5)
                self.assertFalse(any(text in caption.value for caption in at.caption for text in ['中央约 68% 区间不要求高斯。','仅直接绘制 E 时除以 100000','散点按同一 sample_id 联合筛选有效 X/Y。']))
                at.radio(key='mc_plot_kind').set_value('scatter').run()
                self.assertIn('Y 可搜索字段',[x.label for x in at.selectbox])
                self.assertEqual(at.selectbox(key='plot_y_field').options,at.selectbox(key='plot_x_field').options)
                self.assertEqual(at.text_input(key='plot_y_expression').proto.placeholder,'(jz-jr)/(jr+jz+abs(jphi))')
                at.text_input(key='plot_x_expression').set_value('jphi/(jr+jz+abs(jphi))')
                at.text_input(key='plot_y_expression').set_value('(jz-jr)/(jr+jz+abs(jphi))')
                get_label(at.button,'使用保存的样本生成图形').click().run()
                fig=at.session_state['last_plot']['fig']
                np.testing.assert_allclose(fig.data[0].x,[1000/1004,2000/2008,3000/3005])
                np.testing.assert_allclose(fig.data[0].y,[-2/1004,0.,-5/3005])
                at.text_input(key='plot_x_expression').set_value('E-30*jphi')
                at.text_input(key='plot_y_expression').set_value('sqrt（jz）')
                get_label(at.button,'使用保存的样本生成图形').click().run()
                fig=at.session_state['last_plot']['fig']
                np.testing.assert_allclose(fig.data[0].x,[-230000.,-210000.,-190000.])
                np.testing.assert_allclose(fig.data[0].y,[1.,2.,0.])
                at.text_input(key='plot_y_expression').set_value('log10(jz)')
                get_label(at.button,'使用保存的样本生成图形').click().run()
                fig=at.session_state['last_plot']['fig']
                self.assertEqual(np.asarray(fig.data[0].customdata).ravel().tolist(),[20,10])
                self.assertEqual(fig.layout.meta['branches']['fixture']['excluded'],1)
                self.assertTrue(any('部分样本' in w.value for w in at.warning))
                compute.assert_not_called();rvquery.assert_not_called();gaiaquery.assert_not_called()
            pd.testing.assert_frame_equal(pd.read_parquet(filename),frame)
            self.assertEqual(summary_file.read_bytes(),summary_bytes)
            self.assertEqual(len(at.exception),0)
    def test_manual_plot_ranges_apply_reset_and_do_not_recompute(self):
        from sdw.plot_limits import RANGE_INPUT_KEYS
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            path=Path(tmp)
            target=read_json(APP/'examples/target_template.json')
            write_json(path/'config.json',dict(run_id=path.name,target=target,config_fingerprint='synthetic range fixture'))
            write_json(path/'status.json',dict(state='complete',fraction=1,message='synthetic range fixture'))
            frame=pd.DataFrame(dict(sample_id=[30,10,20],source_id=[target['source_id']]*3,
                                    E=[-200000.,-150000.,-100000.],jphi=[10.,20.,30.],jz=[1.,4.,9.]))
            file=path/(target['source_id']+'_samples_fixture.parquet');frame.to_parquet(file,index=False)
            at=self.app();at.session_state['view_run']=str(path);at.run()
            get_label(at.button,'使用保存的样本生成图形').click().run()
            original_y=np.array(at.session_state['last_plot']['fig'].data[0].y,copy=True)
            self.assertNotIn('Y 可搜索字段',[w.label for w in at.selectbox])
            with patch('sdw.ui_results.histogram') as hist,patch('sdw.ui_results.scatter') as scatt,\
                 patch('sdw.storage.load_run') as read,patch('sdw.rv.query_surveys') as query,\
                 patch('sdw.storage.start_job') as mc,patch('sdw.ui_helpers.secrets.randbits') as generate:
                for key,value in zip(RANGE_INPUT_KEYS,['-1.8','-1.2','0','2']):
                    at.text_input(key=key).set_value(value)
                at.session_state['exported_plot']=[str(path/'figures/old.html')]
                get_label(at.button,'应用坐标范围').click().run()
                fig=at.session_state['last_plot']['fig']
                self.assertEqual(list(fig.layout.xaxis.range),[-1.8,-1.2])
                self.assertEqual(list(fig.layout.yaxis.range),[0.,2.])
                np.testing.assert_array_equal(fig.data[0].y,original_y)
                self.assertNotIn('exported_plot',at.session_state)
                graph=__import__('json').loads(at.get('plotly_chart')[0].proto.spec)
                self.assertEqual(graph['layout']['xaxis']['range'],[-1.8,-1.2])
                at.text_input(key='plot_axis_xmin').set_value('2')
                at.text_input(key='plot_axis_xmax').set_value('1')
                get_label(at.button,'应用坐标范围').click().run()
                self.assertEqual(list(at.session_state['last_plot']['fig'].layout.xaxis.range),[-1.8,-1.2])
                self.assertTrue(any('最小值必须小于最大值' in e.value for e in at.error))
                get_label(at.button,'恢复自动范围').click().run()
                self.assertIsNone(at.session_state['last_plot']['fig'].layout.xaxis.range)
                self.assertTrue(at.session_state['last_plot']['fig'].layout.yaxis.autorange)
                self.assertTrue(all(at.text_input(key=k).value=='' for k in RANGE_INPUT_KEYS))
                hist.assert_not_called();scatt.assert_not_called();read.assert_not_called()
                query.assert_not_called();mc.assert_not_called();generate.assert_not_called()
            at.text_input(key='plot_axis_xmin').set_value('-1.8')
            get_label(at.button,'应用坐标范围').click().run()
            at.radio(key='mc_plot_kind').set_value('scatter').run()
            at.text_input(key='plot_x_expression').set_value('E-30*jphi')
            at.text_input(key='plot_y_expression').set_value('sqrt(jz)')
            get_label(at.button,'使用保存的样本生成图形').click().run()
            self.assertTrue(all(at.text_input(key=k).value=='' for k in RANGE_INPUT_KEYS))
            self.assertIsNone(at.session_state['last_plot']['fig'].layout.xaxis.range)
            for key,value in zip(RANGE_INPUT_KEYS,['-2.1e5','-1.4e5','1.2','2.8']):
                at.text_input(key=key).set_value(value)
            get_label(at.button,'应用坐标范围').click().run()
            self.assertEqual(list(at.session_state['last_plot']['fig'].layout.xaxis.range),[-210000.,-140000.])
            self.assertEqual(list(at.session_state['last_plot']['fig'].layout.yaxis.range),[1.2,2.8])
            pd.testing.assert_frame_equal(pd.read_parquet(file),frame)
            self.assertEqual(len(at.exception),0)
            self.assertFalse(any('Session State API' in w.value for w in at.warning))
    def test_custom_rv_content_ids_and_duplicate_additions(self):
        at=self.inject_target(self.app())
        revision=at.session_state['target_revision']
        with patch('sdw.rv.query_surveys') as query,patch('sdw.storage.start_job') as mc:
            at.number_input(key='user_rv').set_value(12.5)
            at.number_input(key='user_rv_error').set_value(1.2)
            get_label(at.button,'添加此 RV 记录').click().run()
            get_label(at.button,'添加此 RV 记录').click().run()
            self.assertEqual(len(at.session_state['custom_records'][revision]),1)
            at.number_input(key='user_rv').set_value(13.5)
            get_label(at.button,'添加此 RV 记录').click().run()
            rows=at.session_state['custom_records'][revision]
            self.assertEqual(len(rows),2)
            self.assertEqual(len({r['record_id'] for r in rows}),2)
            for value,row in zip([12.5,13.5],rows):
                expected=custom_rv(value,1.2,note='用户提供')
                expected['observation_id']='custom:'+fingerprint([value,1.2,'','mjd','utc','用户提供'])[:12]
                expected['record_id']=fingerprint(expected)[:20]
                self.assertEqual(row,expected)
            get_label(at.selectbox,'采用的记录').select(rows[1]['record_id']).run()
            get_label(at.button,'明确采用当前 RV').click().run()
            self.assertEqual(at.session_state['final_rv']['value'],13.5)
            self.assertIsNone(at.session_state['final_rv']['records'][0]['time_mjd_utc'])
            query.assert_not_called();mc.assert_not_called()
        self.assertEqual(len(at.exception),0)
    def test_random_seed_checkbox_generates_once_and_updates_preview_and_config(self):
        with patch('sdw.ui_helpers.secrets.randbits',return_value=4294967295) as generate,\
             patch('streamlit.elements.lib.policies._shown_default_value_warning',False),\
             patch('sdw.rv.query_surveys') as query:
            at=self.inject_target(self.app(),release='DR4')
            self.assertTrue(at.checkbox(key='mc_random_seed').value)
            self.assertEqual(at.number_input(key='mc_seed').value,4294967295)
            self.assertTrue(at.number_input(key='mc_seed').disabled)
            self.assertEqual(at.session_state['gaia_preview']['preview_seed'],4294967295)
            self.assertFalse(any('Session State API' in w.value for w in at.warning))
            at.run()
            get_label(at.checkbox,'缺失相关系数用独立近似').check().run()
            self.assertEqual(at.number_input(key='mc_seed').value,4294967295)
            self.assertEqual(generate.call_count,1)
            generate.assert_called_with(32)
            at.checkbox(key='mc_random_seed').uncheck().run()
            self.assertFalse(at.number_input(key='mc_seed').disabled)
            self.assertEqual(at.number_input(key='mc_seed').value,4294967295)
            at.number_input(key='mc_seed').set_value(17).run()
            self.assertEqual(at.session_state['gaia_preview']['preview_seed'],17)
            self.assertEqual(generate.call_count,1)
            generate.return_value=1234567
            at.checkbox(key='mc_random_seed').check().run()
            self.assertEqual(at.number_input(key='mc_seed').value,1234567)
            self.assertEqual(at.session_state['gaia_preview']['preview_seed'],1234567)
            self.assertEqual(generate.call_count,2)
            get_label(at.selectbox,'距离来源').select('用户自定义').run()
            get_label(at.button,'明确采用当前 RV').click().run()
            with patch('sdw.storage.start_job',side_effect=ValueError('synthetic config capture only')) as mc:
                get_label(at.button,'运行并保存 MC').click().run()
                self.assertEqual(mc.call_count,1)
                self.assertEqual(mc.call_args.args[0]['seed'],1234567)
                self.assertIsInstance(mc.call_args.args[0]['seed'],int)
            self.assertEqual(generate.call_count,2)
            query.assert_not_called()
        self.assertEqual(len(at.exception),0)
    def test_solar_controls_presets_custom_values_and_total_velocity(self):
        at=self.app()
        self.assertIn("PriceWhelan2022",get_label(at.selectbox,"引力势").options)
        self.assertNotIn("引力势（固定模型条件）",[x.label for x in at.selectbox])
        self.assertFalse(any("McMillan 2017 最佳轴对称模型；本地 Agama 原始参数，不随太阳参数缩放" in x.value for x in at.caption))
        self.assertEqual(at.selectbox(key="solar_r0").value,"mcmillan_mean")
        self.assertEqual(at.selectbox(key="solar_z0").value,"bennett2019")
        self.assertEqual(at.selectbox(key="solar_motion").value,"schoenrich")
        self.assertEqual(at.selectbox(key="solar_vlsr").value,"mcmillan_mean")
        at=self.inject_target(at)
        get_label(at.selectbox,"距离来源").select("用户自定义").run()
        get_label(at.button,"明确采用当前 RV").click().run()
        at.selectbox(key="solar_r0").select("gravity2019").run()
        at.selectbox(key="solar_z0").select("juric2008").run()
        at.selectbox(key="solar_motion").select("hogg").run()
        at.selectbox(key="solar_vlsr").select("iau1985").run()
        with patch("sdw.storage.start_job",side_effect=ValueError("fixture: capture only")) as starter:
            get_label(at.button,"运行并保存 MC").click().run()
            s=starter.call_args.args[0]["solar"]
            self.assertEqual(s["position_xyz_kpc"],[-8.178,0.,.025])
            self.assertEqual(s["velocity_xyz_kms"],[10.1,224.,6.7])
            self.assertIn("GRAVITY",s["references"]["R0"]["source"])
        at.selectbox(key="solar_r0").select("custom").run()
        at.number_input(key="solar_r0_custom").set_value(8.4).run()
        at.selectbox(key="solar_z0").select("custom").run()
        at.number_input(key="solar_z0_custom").set_value(.03).run()
        at.selectbox(key="solar_motion").select("custom_peculiar").run()
        at.number_input(key="solar_u_custom").set_value(10.).run()
        at.number_input(key="solar_v_custom_peculiar").set_value(15.).run()
        at.number_input(key="solar_w_custom").set_value(8.).run()
        at.selectbox(key="solar_vlsr").select("custom").run()
        at.number_input(key="solar_vlsr_custom").set_value(230.).run()
        with patch("sdw.storage.start_job",side_effect=ValueError("fixture: capture only")) as starter:
            get_label(at.button,"运行并保存 MC").click().run()
            s=starter.call_args.args[0]["solar"]
            self.assertEqual(s["position_xyz_kpc"],[-8.4,0.,.03])
            self.assertEqual(s["velocity_xyz_kms"],[10.,245.,8.])
        at.selectbox(key="solar_motion").select("bovy").run()
        self.assertTrue(at.selectbox(key="solar_vlsr").disabled)
        with patch("sdw.storage.start_job",side_effect=ValueError("fixture: capture only")) as starter:
            get_label(at.button,"运行并保存 MC").click().run()
            s=starter.call_args.args[0]["solar"]
            self.assertEqual(s["V"],241.92)
            self.assertIsNone(s["vlsr"])
        self.external_query.assert_called_once()
        self.assertEqual(len(at.exception),0)
    def test_distance_controls_follow_selected_source(self):
        at=self.app()
        self.assertEqual(get_label(at.selectbox,"距离来源").options,["星表距离","用户自定义"])
        self.assertNotIn("Gaia 距离方法",[x.label for x in at.selectbox])
        self.assertNotIn("EDSD 先验尺度 L [kpc]",[x.label for x in at.number_input])
        self.assertNotIn("Bailer-Jones 类型",[x.label for x in at.selectbox])
        get_label(at.selectbox,"距离来源").select("用户自定义").run()
        at=self.inject_target(at)
        self.external_query.assert_not_called()
        self.link_query.assert_not_called()
        self.assertNotIn("明确采用当前距离",[x.label for x in at.button])
        get_label(at.number_input,"距离 [kpc]").set_value(2.).run()
        get_label(at.button,"明确采用当前 RV").click().run()
        self.assertFalse(get_label(at.button,"运行并保存 MC").disabled)
        with patch("sdw.storage.start_job",side_effect=ValueError("fixture: capture configuration without running")) as starter:
            get_label(at.button,"运行并保存 MC").click().run()
            saved=starter.call_args.args[0]
            self.assertEqual(saved["distance_mode"],"用户自定义")
            self.assertEqual(saved["distance_adoption"]["method"],"custom")
            self.assertEqual(len(saved["branches"]),1)
            self.assertEqual(saved["branches"][0]["key"],"custom")
            self.assertEqual(saved["branches"][0]["p50"],2.)
        self.assertEqual(len(at.exception),0)
    def test_both_bj_types_are_displayed_and_adopted_independently(self):
        self.external_query.side_effect=self.catalog_fixture
        at=self.inject_target(self.app())
        self.external_query.assert_called_once()
        self.assertEqual(self.external_query.call_args.args[1],"both")
        self.assertEqual(set(at.session_state["distances"][i]["key"] for i in [0,1]),{"bj2021_geo","bj2021_photogeo"})
        options=get_label(at.selectbox,"采用的距离来源").options
        self.assertTrue(any("geometric" in label and "photogeometric" not in label for label in options))
        self.assertTrue(any("photogeometric" in label for label in options))
        self.assertNotIn("Bailer-Jones 类型",[x.label for x in at.selectbox])
        get_label(at.button,"明确采用当前 RV").click().run()
        self.assertTrue(get_label(at.button,"运行并保存 MC").disabled)
        for key,median in [("bj2021_geo",1.),("bj2021_photogeo",1.2)]:
            get_label(at.selectbox,"采用的距离来源").select(key).run()
            self.assertTrue(get_label(at.button,"运行并保存 MC").disabled)
            get_label(at.button,"明确采用当前距离").click().run()
            self.assertEqual(at.session_state["final_distance"]["key"],key)
            self.assertEqual(at.session_state["final_distance"]["p50"],median)
            with patch("sdw.storage.start_job",side_effect=ValueError("fixture: capture only")) as starter:
                get_label(at.button,"运行并保存 MC").click().run()
                c=starter.call_args.args[0]
                self.assertEqual(c["distance_adoption"]["source_key"],key)
                self.assertEqual([d["key"] for d in c["branches"]],[key])
                self.assertEqual(len(c["distance_candidates"]),4)
        self.external_query.assert_called_once()
        self.assertEqual(len(at.exception),0)
    def test_gaia_correction_display_and_preview_cache(self):
        for release in ["DR3","DR4"]:
            with self.subTest(release=release),patch("sdw.distances.gaia_distance",wraps=gaia_distance) as preview:
                at=self.inject_target(self.app(),release)
                d=at.session_state["gaia_preview"]
                z=d["zero_point"]
                self.assertEqual(get_label(at.metric,"零点校正值 Z [mas]").value,f"{z['zero_point_mas']:+.8g}")
                self.assertEqual(get_label(at.metric,"校正后视差 [mas]").value,f"{z['corrected_parallax_mas']:.8g}")
                self.assertEqual(d["preview_n_samples"],1000)
                self.assertNotIn("Bailer-Jones 类型",[x.label for x in at.selectbox])
                self.assertFalse(any("距离预览：" in x.value for x in at.caption))
                preview.assert_called_once()
                get_label(at.number_input,"MC 次数 / 分支").set_value(20).run()
                preview.assert_called_once()
                get_label(at.number_input,"随机种子").set_value(17).run()
                self.assertEqual(preview.call_count,2)
                self.assertEqual(at.session_state["gaia_preview"]["preview_seed"],17)
                self.assertNotEqual(at.session_state["gaia_preview"]["p50"],d["p50"])
                self.assertEqual(len(at.exception),0)
    def test_plot_changes_do_not_query_or_compute(self):
        temporary=tempfile.TemporaryDirectory(dir=RUNTIME,prefix="ui_fixture_synthetic_")
        self.addCleanup(temporary.cleanup)
        path=Path(temporary.name)
        t=read_json(APP/"examples/target_template.json")
        write_json(path/"config.json",dict(run_id=path.name,target=t,config_fingerprint="fixture"))
        write_json(path/"status.json",dict(state="complete",fraction=1,message="UI fixture only"))
        df=pd.DataFrame(dict(sample_id=np.arange(20),source_id=[t["source_id"]]*20,
                             E=np.linspace(-100,-80,20),jphi=np.linspace(1000,1200,20)))
        df.to_parquet(path/(t["source_id"]+"_samples_custom.parquet"),index=False)
        summarize(df,"custom").to_csv(path/(t["source_id"]+"_summary_custom.csv"),index=False)
        at=self.app()
        at.session_state["view_run"]=str(path)
        with patch("sdw.storage.start_job",side_effect=AssertionError("plot started MC")) as compute,patch("sdw.catalogs.search_gaia",side_effect=AssertionError("plot queried Gaia")) as query:
            at.run()
            self.assertEqual(len(at.exception),0)
            get_label(at.slider,"bins").set_value(35)
            get_label(at.button,"使用保存的样本生成图形").click().run()
            self.assertEqual(len(at.exception),0)
            self.assertEqual(at.session_state["last_plot"]["bins"],35)
            get_label(at.radio,"绘图类型").set_value("scatter")
            get_label(at.button,"使用保存的样本生成图形").click().run()
            self.assertEqual(len(at.exception),0)
            self.assertEqual(at.session_state["last_plot"]["kind"],"scatter")
            compute.assert_not_called();query.assert_not_called()
    def test_external_distance_requires_a_confirmed_target(self):
        at=self.app()
        self.assertTrue(get_label(at.button,"重新查询星表距离").disabled)
        self.external_query.assert_not_called()
        self.assertTrue(any("自动获取四种" in x.value for x in at.info))
    def test_external_distance_dr3_queries_directly(self):
        at=self.app()
        get_label(at.checkbox,"本次强制重新请求服务（否则可用 24 小时查询缓存）").check().run()
        at=self.inject_target(at)
        self.link_query.assert_not_called()
        self.external_query.assert_called_once()
        self.assertEqual(self.external_query.call_args.args[0],at.session_state["target"]["source_id"])
        self.assertFalse(self.external_query.call_args.args[2])
        self.assertIsNone(at.session_state["final_distance"])
        at.run()
        get_label(at.number_input,"MC 次数 / 分支").set_value(20).run()
        self.external_query.assert_called_once()
        self.assertEqual(len(at.exception),0)
    def test_external_distance_dr4_unique_match_is_automatic(self):
        sid="900000000000000002"
        self.link_query.return_value=dict(status="ok",rows=[dict(dr3_source_id=sid)])
        self.external_query.side_effect=self.catalog_fixture
        at=self.inject_target(self.app(),"DR4")
        self.link_query.assert_called_once()
        self.external_query.assert_called_once()
        self.assertEqual(self.external_query.call_args.args[0],sid)
        self.assertEqual(at.session_state["confirmed_link"],sid)
        self.assertIn("自动采用",at.session_state["selected_link"]["adoption_rule"])
        self.assertNotIn("待确认的 DR3 对应目标",[x.label for x in at.selectbox])
        self.assertNotIn("确认关联并查询距离目录",[x.label for x in at.button])
        at.run()
        self.external_query.assert_called_once()
        self.assertEqual(len(at.exception),0)
    def test_external_distance_dr4_confirms_multiple_candidates(self):
        candidates=[dict(dr3_source_id="900000000000000002",probable_match=False),
                    dict(dr3_source_id="900000000000000003",probable_match=True)]
        self.link_query.return_value=dict(status="ok",rows=candidates)
        self.external_query.side_effect=self.catalog_fixture
        at=self.inject_target(self.app(),"DR4")
        self.link_query.assert_called_once()
        self.external_query.assert_not_called()
        self.assertIsNone(at.session_state["confirmed_link"])
        self.assertTrue(get_label(at.button,"确认关联并查询距离目录").disabled)
        get_label(at.selectbox,"待确认的 DR3 对应目标").select(1).run()
        get_label(at.button,"确认关联并查询距离目录").click().run()
        self.external_query.assert_called_once()
        self.assertEqual(self.external_query.call_args.args[0],candidates[1]["dr3_source_id"])
        self.assertFalse(self.external_query.call_args.args[2])
        get_label(at.button,"重新查询星表距离").click().run()
        self.link_query.assert_called_once()
        self.assertEqual(self.external_query.call_count,2)
        self.assertEqual(self.external_query.call_args.args[:3],(candidates[1]["dr3_source_id"],"both",True))
        self.assertEqual(at.session_state["confirmed_link"],candidates[1]["dr3_source_id"])
        at.text_input(key="query_sid").set_value("900000000000000004").run()
        self.assertTrue(get_label(at.button,"重新查询星表距离").disabled)
        self.assertEqual(self.external_query.call_count,2)
        self.assertEqual(len(at.exception),0)
    def test_external_distance_no_link_and_service_failure(self):
        from sdw.catalogs import CatalogError
        for outcome in [dict(status="no_match",rows=[]),CatalogError("fixture service failure")]:
            with self.subTest(outcome=outcome):
                self.link_query.side_effect=outcome if isinstance(outcome,Exception) else None
                self.link_query.return_value=outcome
                at=self.inject_target(self.app(),"DR4")
                self.external_query.assert_not_called()
                if isinstance(outcome,Exception):
                    self.assertTrue(any("关联查询失败" in x.value for x in at.error))
                else:
                    self.assertTrue(any("没有官方 DR3 对应源" in x.value for x in at.warning))
                get_label(at.button,"明确采用当前距离").click().run()
                get_label(at.button,"明确采用当前 RV").click().run()
                self.assertFalse(get_label(at.button,"运行并保存 MC").disabled)
                self.assertEqual(len(at.exception),0)
    def test_partial_catalogue_failure_and_retry_invalidate_adoption(self):
        records=self.catalog_fixture("fixture","both")
        records[-1]=dict(key="starhorse",label="fixture SH",status="request_failed",reason="fixture failure")
        self.external_query.side_effect=None
        self.external_query.return_value=records
        at=self.inject_target(self.app())
        self.assertNotIn("starhorse",get_label(at.selectbox,"采用的距离来源").value or "")
        get_label(at.selectbox,"采用的距离来源").select("bj2021_geo").run()
        get_label(at.button,"明确采用当前距离").click().run()
        get_label(at.button,"明确采用当前 RV").click().run()
        self.assertFalse(get_label(at.button,"运行并保存 MC").disabled)
        get_label(at.button,"重新查询星表距离").click().run()
        self.assertTrue(get_label(at.button,"运行并保存 MC").disabled)
        self.assertEqual(self.external_query.call_count,2)
        self.assertEqual(len(at.exception),0)
    def test_real_background_job_keeps_current_fingerprint(self):
        from sdw.storage import start_job
        temporary=tempfile.TemporaryDirectory(dir=RUNTIME)
        self.addCleanup(temporary.cleanup)
        test_runs=Path(temporary.name)
        # A regression run must not become a saved user result or take the
        # live application's process lock. The worker only removes its own ID.
        for name,value in [('sdw.storage.RUNS',test_runs),('sdw.storage.LOCK',test_runs/'active.json'),
                           ('sdw.ui_results.RUNS',test_runs)]:
            isolated=patch(name,value);isolated.start();self.addCleanup(isolated.stop)
        at=self.inject_target(self.app())
        get_label(at.selectbox,"引力势").select("PriceWhelan2022").run()
        get_label(at.number_input,"MC 次数 / 分支").set_value(8).run()
        get_label(at.button,"明确采用当前距离").click().run()
        get_label(at.button,"明确采用当前 RV").click().run()
        at.text_input(key="mc_save_name").set_value("星流候选 A.zip")
        with patch("sdw.storage.start_job",wraps=start_job) as starter:
            get_label(at.button,"运行并保存 MC").click().run()
            deadline=time.monotonic()+35
            while at.session_state["active_run"] and time.monotonic()<deadline:
                time.sleep(.25)
                at.run()
            self.assertEqual(len(at.exception),0)
            self.assertIsNone(at.session_state["active_run"])
            path=Path(at.session_state["view_run"])
            self.assertEqual(path.name,"星流候选 A")
            status=read_json(path/"status.json")
            self.assertEqual(status["state"],"complete",(path/"run.log").read_text()[-2000:])
            saved=read_json(path/"config.json")
            self.assertEqual(saved["run_id"],path.name)
            self.assertEqual(saved["distance_mode"],"星表距离")
            self.assertEqual(saved["distance_adoption"]["source_key"],"gaia_zpc")
            self.assertEqual(len(saved["branches"]),1)
            self.assertEqual(len(saved["distance_candidates"]),4)
            self.assertEqual(saved["potential"]["name"],"PriceWhelan2022")
            self.assertEqual(saved["solar"]["selections"]["motion"],"schoenrich")
            samples = pd.read_parquet(next(path.glob("*_samples_*.parquet")))
            self.assertNotIn("action_jphi", samples.columns)
            self.assertIn("jphi", samples.columns)
            self.assertNotIn("action_jphi", pd.read_csv(path/"summary_all.csv").variable.tolist())
            self.assertTrue(any("结果对应当前配置" in x.value for x in at.success))
            with patch("sdw.ui_helpers.RUNTIME",test_runs),patch("streamlit.download_button") as download:
                get_label(at.button,"准备整次运行 ZIP").click().run()
                self.assertTrue(any(call.kwargs.get("file_name")=="星流候选 A.zip" for call in download.call_args_list))
            at.text_input(key="mc_save_name").set_value("下一次运行").run()
            self.assertTrue(any("结果对应当前配置" in x.value for x in at.success))
            at.selectbox(key="solar_r0").select("mcmillan_best").run()
            self.assertTrue(any("此读取结果不对应当前参数设置" in x.value for x in at.warning))
            get_label(at.selectbox,"引力势").select("MWPotential2014").run()
            self.assertTrue(any("此读取结果不对应当前参数设置" in x.value for x in at.warning))
            starter.assert_called_once()


if __name__=="__main__":unittest.main(verbosity=2)
