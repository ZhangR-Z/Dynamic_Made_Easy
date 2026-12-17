"""Storage-policy tests. Synthetic science stubs here; native checks are separate."""
import copy
import io
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from sdw.paths import APP,RUNTIME,RUNS
from sdw.common import fingerprint
from sdw.memory_calculation import calculate
from sdw.memory_exports import bundle,sample_csv_bytes
from sdw.memory_ui import release_memory
from sdw.storage import import_run,load_run
from sdw.substructure.memory import calculate_association
from sdw.substructure.cache import load_evaluation
from sdw.substructure.chemistry import chemical_samples
from tests.test_core import config
from tests import test_app as app_tests
get_label=app_tests.get_label


def synthetic_science(samples,pot,finder,solar,integration,progress=None):
    n=len(samples["sample_id"])
    merged={k:np.asarray(v).copy() for k,v in samples.items()}
    values=dict(x=-8.,y=0.,z=.2,vx=0.,vy=200.,vz=10.,E=-150000.,jphi=1600.,circ=.8,
                jr=10.,jz=80.,ec=.3,rperi=7.,rapo=9.,zmax=.8)
    merged.update({k:np.full(n,v) for k,v in values.items()})
    for key in ("dynamics_reason","action_reason"):merged[key]=np.full(n,"ok")
    for key in ("input_sha256","dyn_input_sha256","action_input_sha256"):merged[key]=np.array([str(i) for i in range(n)])
    if progress:progress(n,n)
    return merged,dict(same_inputs_verified=True,sample_count=n)


def synthetic_result(c=None):
    with patch("sdw.memory_calculation.load_readonly_potential",return_value=(None,None)),\
         patch("sdw.memory_calculation.check_potential",return_value={}),\
         patch("sdw.memory_calculation.compute_shared",side_effect=synthetic_science):
        return calculate(c or config(8),"session_synthetic_test")


def synthetic_association(result):
    with patch("sdw.substructure.memory.load_readonly_potential",return_value=(None,None)),\
         patch("sdw.science.compute_shared",side_effect=synthetic_science):
        return calculate_association(result,{}, {},"association_synthetic_test")


class CompletedJob:
    kind="mc"
    def __init__(self,result):self.result=result
    def status(self):return self.result["status"]
    def log_text(self):return "synthetic UI test only"


class MemoryResultTests(unittest.TestCase):
    def test_sample_csv_preserves_every_draw_with_only_physical_fields(self):
        frame = pd.DataFrame(dict(
            sample_id=np.arange(10000), E=np.linspace(-160001.3, -120000.7, 10000),
            vPhi=np.linspace(-233.5, -229.5, 10000), dynamics_reason="无定义", dynamics_valid=False,
        ))
        frame.loc[2, ["E", "vPhi"]] = np.nan
        text = sample_csv_bytes(frame).decode("ascii")
        self.assertIn("\nNaN,NaN\n", text)
        readback = pd.read_csv(io.StringIO(text), float_precision="round_trip")
        pd.testing.assert_frame_equal(readback, frame[["E", "vPhi"]], check_exact=True)

    def test_no_result_files_and_same_seed_stream_and_inputs(self):
        before=set(RUNS.rglob("*"));c=config(24);signature=fingerprint(c)
        with patch.object(Path,"write_bytes",side_effect=AssertionError("no file writes")),\
             patch.object(Path,"write_text",side_effect=AssertionError("no file writes")),\
             patch.object(Path,"mkdir",side_effect=AssertionError("no directories")),\
             patch.object(pd.DataFrame,"to_parquet",side_effect=AssertionError("no parquet files")):
            a=synthetic_result(c);b=synthetic_result(c)
        self.assertEqual(set(RUNS.rglob("*")),before)
        self.assertEqual(fingerprint(c),signature)
        self.assertEqual(a["config"]["config_fingerprint"],signature)
        self.assertFalse(a["persistent"]);self.assertIsNone(a["path"])
        branch=c["branches"][0]["key"]
        pd.testing.assert_frame_equal(a["samples"][branch],b["samples"][branch])
        pd.testing.assert_frame_equal(a["inputs"][branch],a["samples"][branch][a["inputs"][branch].columns])
        self.assertTrue(a["samples"][branch].source_id.map(lambda x:isinstance(x,str)).all())
        from sdw.sampling import generate_samples
        seed=np.random.SeedSequence([c["seed"],int(fingerprint(branch)[:8],16)]).generate_state(1).item()
        expected,_=generate_samples(c["target"],c["branches"][0],c["final_rv"],n=24,seed=seed,missing_correlations=c["missing_correlations"])
        for key,value in expected.items():np.testing.assert_array_equal(a["inputs"][branch][key],value)

    def test_partial_branch_failure_preserves_success_and_all_inputs(self):
        c=config(8);other=copy.deepcopy(c["branches"][0]);other["key"]="failed_fixture";c["branches"].append(other)
        count=0
        def sometimes(*args,**kwargs):
            nonlocal count
            count+=1
            if count==2:raise ValueError("synthetic branch error")
            return synthetic_science(*args,**kwargs)
        with patch("sdw.memory_calculation.load_readonly_potential",return_value=(None,None)),\
             patch("sdw.memory_calculation.check_potential",return_value={}),\
             patch("sdw.memory_calculation.compute_shared",side_effect=sometimes):
            result=calculate(c,"session_partial_test")
        self.assertEqual(result["status"]["state"],"complete_with_errors")
        self.assertEqual(len(result["samples"]),1);self.assertEqual(len(result["inputs"]),2)
        self.assertIn("synthetic branch error",result["metadata"]["branches"]["failed_fixture"]["reason"])

    def test_memory_reference_cache_reuses_exact_observations(self):
        from sdw.solar import solar_spec

        c=config()
        c["solar"]=solar_spec(vlsr_key="iau1985")
        result=synthetic_result(c);branch=next(iter(result["samples"]))
        a=synthetic_association(result)
        self.assertEqual(a["status"]["state"],"complete")
        self.assertEqual(a["metadata"]["branches"][branch]["mode"],"B_recomputed_same_observations")
        with patch("sdw.substructure.memory.load_readonly_potential",side_effect=AssertionError("no reintegration")),\
             patch("sdw.science.compute_shared",side_effect=AssertionError("no reintegration")),\
             patch.object(Path,"write_bytes",side_effect=AssertionError("no file writes")),\
             patch.object(Path,"write_text",side_effect=AssertionError("no file writes")),\
             patch.object(Path,"mkdir",side_effect=AssertionError("no directories")):
            b=calculate_association(result,{"measurements":{"FeH":{"value":-2.5,"error":.1}}},a["reference_cache"],"second")
        self.assertTrue(b["metadata"]["branches"][branch]["feature_cache_hit"])
        for field in ("sample_id","ra","dec","distance","pmra","pmdec","rv"):
            np.testing.assert_array_equal(b["branches"][branch]["features"][field],result["samples"][branch][field])
        reference_vlsr=b["metadata"]["reference_profile"]["solar"]["vlsr"]
        self.assertNotEqual(reference_vlsr,c["solar"]["vlsr"])
        self.assertEqual(b["metadata"]["toomre_vlsr_kms"],reference_vlsr)
        features=b["branches"][branch]["features"]
        np.testing.assert_allclose(features.v_lsr2_zhang2024,
                                   features.vx**2+(features.vy-reference_vlsr)**2+features.vz**2)
        self.assertEqual(len(b["summary"]),15)

    def test_exact_reference_profile_reuses_main_samples(self):
        from sdw.solar import solar_spec
        from sdw.substructure.reference_frame import reference_profile
        profile=reference_profile();c=config(8)
        c.update(potential=profile["potential"],solar=solar_spec(),integration=profile["integration"])
        result=synthetic_result(c)
        with patch("sdw.substructure.memory.load_readonly_potential",side_effect=AssertionError("no integration")),\
             patch("sdw.science.compute_shared",side_effect=AssertionError("no integration")):
            association=calculate_association(result,{}, {},"reuse_test")
        self.assertEqual(association["status"]["state"],"complete")
        self.assertEqual(association["metadata"]["branches"][c["branches"][0]["key"]]["mode"],"A_reused_identical_analysis")

    def test_raw_queries_are_frozen_in_memory(self):
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            raw=Path(tmp)/"synthetic.response";raw.write_bytes(b"first synthetic query")
            c=config(8);c["target"]["query_provenance"]={"raw_file":str(raw)}
            result=synthetic_result(c)
            raw.write_bytes(b"later unrelated query")
            with zipfile.ZipFile(io.BytesIO(bundle(result))) as archive:
                self.assertEqual(archive.read("raw_queries/synthetic.response"),b"first synthetic query")
            self.assertNotIn("run_raw_file",c["target"]["query_provenance"])

    def test_posterior_bytes_and_download_zip_round_trip(self):
        raw=b"sample_id,FeH,MgMn\n0,-2.5,0.2\n1,-1.5,0.4\n"
        frame,meta=chemical_samples([0,1],dict(posterior_bytes=raw,posterior_format="csv",posterior_paired=True))
        self.assertEqual(frame.FeH.tolist(),[-2.5,-1.5]);self.assertNotIn("posterior_bytes",meta["config"])
        self.assertIn("posterior_sha256",meta["config"])
        result=synthetic_result();result["association"]=synthetic_association(result)
        before=set(RUNS.rglob("*"))
        with patch.object(Path,"write_bytes",side_effect=AssertionError("no file writes")),\
             patch.object(Path,"write_text",side_effect=AssertionError("no file writes")),\
             patch.object(Path,"mkdir",side_effect=AssertionError("no directories")):
            data=bundle(result)
        self.assertEqual(set(RUNS.rglob("*")),before)
        with zipfile.ZipFile(io.BytesIO(data)) as archive:
            self.assertIn("config.json",archive.namelist())
            self.assertEqual(len([s for s in archive.namelist() if "sample_flags" in s]),1)
        # Explicit import is the user-requested persistent operation, tested in
        # an automatically cleaned, newly created test directory only.
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp,patch("sdw.storage.RUNS",Path(tmp)):
            path=import_run(data);loaded=load_run(path);branch=next(iter(result["samples"]))
            pd.testing.assert_frame_equal(loaded["samples"][branch],result["samples"][branch])
            evaluation=load_evaluation(path/"substructure/evaluations"/result["association"]["evaluation_id"],load_samples=True)
            pd.testing.assert_frame_equal(evaluation["branches"][branch]["flags"],result["association"]["branches"][branch]["flags"])
            pd.testing.assert_frame_equal(evaluation["branches"][branch]["features"],result["association"]["branches"][branch]["features"])

    def test_release_drops_unsaved_frames_and_prepared_exports(self):
        result=synthetic_result();job=CompletedJob(result)
        state=dict(_memory_result=result,_memory_job=job,_memory_view=True,_prepared_memory_zip=b"zip",view_run=None)
        release_memory(state)
        self.assertEqual(state,{"view_run":None})


class MemoryUITests(unittest.TestCase):
    setUp=app_tests.AppTests.setUp
    empty_distances=staticmethod(app_tests.AppTests.empty_distances)
    app=app_tests.AppTests.app
    inject_target=app_tests.AppTests.inject_target
    def test_optional_save_dispatch_and_plots_never_write_or_recompute(self):
        at=self.inject_target(self.app())
        get_label(at.selectbox,"距离来源").select("用户自定义").run()
        get_label(at.number_input,"MC 次数 / 分支").set_value(8).run()
        get_label(at.button,"明确采用当前 RV").click().run()
        self.assertTrue(at.checkbox(key="mc_save_results").value)
        at.checkbox(key="mc_save_results").uncheck().run()
        before=set(RUNS.rglob("*"))
        with patch("sdw.memory_jobs.start_mc",side_effect=lambda c:CompletedJob(synthetic_result(c))) as starter,\
             patch("sdw.storage.start_job",side_effect=AssertionError("must not save")) as saved,\
             patch("sdw.memory_jobs.active_job",return_value=None):
            get_label(at.button,"运行 MC（不保存）").click().run()
            self.assertEqual(len(at.exception),0)
            self.assertTrue(at.session_state["_memory_view"])
            self.assertTrue(any("结果对应当前配置" in s.value for s in at.success))
            self.assertTrue(any(d.proto.label=="将MC结果保存为CSV" for d in at.get("download_button")))
            self.assertEqual(len(at.session_state["_prepared_sample_csv"]["data"].splitlines()), 9)
            get_label(at.button,"使用当前样本生成图形").click().run()
            get_label(at.button,"准备图形 HTML（仅内存）").click().run()
            self.assertTrue(any(d.proto.label=="下载图形 HTML" for d in at.get("download_button")))
            at.radio(key="mc_plot_kind").set_value("scatter").run()
            get_label(at.button,"使用当前样本生成图形").click().run()
            get_label(at.button,"准备本次结果 ZIP（仅内存）").click().run()
            self.assertTrue(any(d.proto.label=="下载本次结果 ZIP" for d in at.get("download_button")))
            at.checkbox(key="mc_save_results").check().run()
            self.assertTrue(any("仅在当前会话内存" in x.value for x in at.info))
            starter.assert_called_once();saved.assert_not_called()
            self.assertEqual(set(RUNS.rglob("*")),before)
            self.assertEqual(len(at.exception),0)

    def test_memory_association_plots_use_ram_frames(self):
        result=synthetic_result();result["association"]=synthetic_association(result)
        at=self.app();at.session_state["_memory_result"]=result;at.session_state["_memory_view"]=True
        with patch("sdw.substructure.ui.start_association",side_effect=AssertionError("no files")),\
             patch("sdw.memory_jobs.start_association",side_effect=AssertionError("no computation")),\
             patch("sdw.substructure.ui.export_association_plot",side_effect=AssertionError("no files")):
            at.run();self.assertEqual(len(at.exception),0)
            get_label(at.button,"绘制当前判据结果").click().run()
            get_label(at.button,"准备判据图 HTML（仅内存）").click().run()
            self.assertTrue(any(d.proto.label=="下载判据图 HTML" for d in at.get("download_button")))
            self.assertEqual(len(at.exception),0)

    def test_memory_association_completes_once_and_chemical_upload_stays_in_ram(self):
        result=synthetic_result();at=self.app()
        at.session_state["_memory_result"]=result;at.session_state["_memory_view"]=True
        prefix="sub_memory_"+result["run_id"]+"_"
        before=set((RUNTIME/"uploads").iterdir())
        from types import SimpleNamespace
        upload=SimpleNamespace(name="posterior.csv",getvalue=lambda:b"FeH\n-2.5\n-1.5\n")
        with patch("sdw.memory_jobs.start_association",side_effect=lambda r,c:CompletedJob(synthetic_association(r))) as starter,\
             patch("sdw.substructure.ui.st.file_uploader",side_effect=lambda label,*a,**k:upload if label=="联合丰度样本 CSV / Parquet" else None):
            at.run()
            at.radio(key=prefix+"chem_mode").set_value("已保存联合丰度后验").run()
            get_label(at.button,"执行子结构关联").click().run()
            self.assertEqual(len(at.exception),0)
            self.assertEqual(starter.call_args.args[1]["posterior_bytes"],upload.getvalue())
            self.assertNotIn("posterior_file",starter.call_args.args[1])
            self.assertIn("association",at.session_state["_memory_result"])
            at.run();starter.assert_called_once()
        self.assertEqual(set((RUNTIME/"uploads").iterdir()),before)


if __name__=="__main__":unittest.main(verbosity=2)
