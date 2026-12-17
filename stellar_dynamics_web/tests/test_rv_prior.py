"""Prior projection, width, row pairing and explicit UI adoption."""
import ast
import io
import sys
import unittest
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from sdw.paths import APP,PROJECT
from sdw.rv_prior import model_for_target,adopt_prior,mean_from_galactic,mean_from_icrs,sample_prior,validate_prior
from sdw.solar import solar_spec
from sdw.sampling import generate_samples
from sdw.storage import validate_config,summarize
from sdw.distances import custom_distance
from sdw.plots import candidates
from tests.test_core import target,config
from tests import test_app as app_tests
from tests.test_memory_results import synthetic_result
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u


def adopted(t=None,s=None):return adopt_prior(model_for_target(t or target(),s or solar_spec()))


class RVPriorTests(unittest.TestCase):
    def test_mean_matches_original_function_and_cardinal_directions(self):
        tree=ast.parse((PROJECT/"Eaction_agama.py").read_text())
        node=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=="getrv")
        ns=dict(np=np,vlsr=233.1)
        exec(compile(ast.Module(body=[node],type_ignores=[]),"Eaction_agama.py:getrv","exec"),ns)
        l=np.array([0.,90.,180.,270.,0.,138.]);b=np.array([0.,0.,0.,0.,90.,-36.])
        actual=mean_from_galactic(l,b,[11.1,245.34,7.25])
        np.testing.assert_array_equal(actual,ns["getrv"](l,b))
        np.testing.assert_allclose(actual[:5],[-11.1,-245.34,11.1,245.34,-7.25],atol=1e-12)

    def test_astropy_independent_dot_projection_and_isotropic_variance(self):
        ra=np.array([0.,45.,130.,180.,270.,359.]);dec=np.array([-80.,-30.,0.,20.,60.,89.])
        gal=SkyCoord(ra=ra*u.deg,dec=dec*u.deg,frame="icrs").galactic
        vectors=gal.cartesian.xyz.value.T
        sun=np.array([11.1,245.34,7.25])
        np.testing.assert_allclose(mean_from_icrs(ra,dec,sun),-vectors@sun,atol=1e-12)
        variance=np.einsum("ni,ij,nj->n",vectors,np.eye(3)*120**2,vectors)
        np.testing.assert_allclose(np.sqrt(variance),120.,rtol=1e-14)
        # A real 3D isotropic draw projects to width 120, independent of direction.
        velocities=np.random.default_rng(42).normal(0,120,(100000,3))
        np.testing.assert_allclose(np.std(velocities@vectors.T,axis=0),120.,atol=.8)

    def test_current_sun_total_velocity_and_stale_configuration_validation(self):
        t=target();sun=solar_spec();prior=model_for_target(t,sun)
        self.assertEqual(prior["solar_total_velocity_kms"],[sun[k] for k in ("U","V","W")])
        self.assertEqual(prior["sigma_kms"],120.)
        c=config(8);c["final_rv"]=adopted(c["target"],c["solar"])
        validate_config(c)
        c["solar"]=dict(c["solar"],V=c["solar"]["V"]+1.)
        with self.assertRaisesRegex(ValueError,"太阳速度已改变"):validate_config(c)
        with self.assertRaises(ValueError):validate_prior(dict(prior,sigma_kms=100.))
        with self.assertRaises(ValueError):validate_prior(dict(prior,stellar_covariance_kms2=np.diag([120**2,100**2,120**2]).tolist()))

    def test_sampler_uses_each_direction_and_never_treats_prior_as_measurement(self):
        t=target();rv=adopted(t);distance=custom_distance(1.,.1)
        a,meta=generate_samples(t,distance,rv,n=10000,seed=12)
        b,_=generate_samples(t,distance,rv,n=10000,seed=12)
        for key in a:np.testing.assert_array_equal(a[key],b[key])
        np.testing.assert_allclose(a["rv_prior_mean"],mean_from_icrs(a["ra"],a["dec"],rv["prior"]["solar_total_velocity_kms"]),atol=0)
        np.testing.assert_allclose(a["rv"]-a["rv_prior_mean"],a["rv_gsr_prior_sample"],atol=6e-14)
        self.assertAlmostEqual(a["rv_gsr_prior_sample"].std(),120.,delta=2.)
        self.assertEqual(rv["records"],[]);self.assertEqual(rv["record_ids"],[])
        self.assertTrue(rv["is_prior"]);self.assertEqual(meta["rv_prior"]["uncertainty_kind"],"population_prior_dispersion")
        for key in ("rv_prior_mean","rv_gsr_prior_sample"):
            self.assertIn(key,candidates({"custom":pd.DataFrame(a)}))
            self.assertIn(key,summarize(a,"custom").variable.tolist())
        stream=io.BytesIO();pd.DataFrame(a).to_parquet(stream,index=False);stream.seek(0)
        pd.testing.assert_frame_equal(pd.read_parquet(stream),pd.DataFrame(a))

    def test_fixed_direction_still_has_sigma120_and_ordinary_rv_unchanged(self):
        t=target();rv=adopted(t)
        ra=np.repeat([10.,250.],50000);dec=np.repeat([-45.,70.],50000)
        values,fields,_=sample_prior(ra,dec,rv,np.random.default_rng(42))
        for indices in (slice(0,50000),slice(50000,None)):
            self.assertAlmostEqual(values[indices].std(),120.,delta=.8)
            median_se=120*np.sqrt(np.pi/(2*50000))
            self.assertAlmostEqual(np.median(values[indices]-fields["rv_prior_mean"][indices]),0.,delta=5*median_se)
        ordinary,meta=generate_samples(t,custom_distance(1.,.1),dict(value=25.,error=2.),n=16,seed=11)
        self.assertNotIn("rv_prior_mean",ordinary);self.assertNotIn("rv_prior",meta)


class RVPriorUITests(unittest.TestCase):
    setUp=app_tests.AppTests.setUp
    empty_distances=staticmethod(app_tests.AppTests.empty_distances)
    app=app_tests.AppTests.app
    inject_target=app_tests.AppTests.inject_target

    def ready(self,no_rv=False):
        at=self.app();app_tests.get_label(at.selectbox,"距离来源").select("用户自定义").run()
        at=self.inject_target(at)
        if no_rv:
            t=dict(at.session_state["target"],radial_velocity=None,radial_velocity_error=None)
            at.session_state["target"]=t
            at.run()
        return at

    def test_no_rv_prior_can_be_adopted_and_manual_draft_restored(self):
        at=self.ready(no_rv=True)
        at.number_input(key="user_rv").set_value(42.).run()
        at.number_input(key="user_rv_error").set_value(3.).run()
        with patch("sdw.storage.start_job") as compute,patch("sdw.rv.query_surveys") as query:
            at.checkbox(key="user_rv_distribution_prior").check().run()
            self.assertEqual(at.selectbox(key="rv_adopt_method").value,"采用用户自定义值")
            fields=[w for w in at.number_input if w.label in {"RV [km/s]","RV error [km/s]"}]
            self.assertTrue(all(w.disabled for w in fields))
            self.assertEqual(app_tests.get_label(fields,"RV error [km/s]").value,120.)
            self.assertTrue(app_tests.get_label(at.button,"添加此 RV 记录").disabled)
            app_tests.get_label(at.button,"明确采用当前 RV").click().run()
            final=at.session_state["final_rv"]
            self.assertTrue(final["is_prior"]);self.assertEqual(final["records"],[])
            self.assertFalse(app_tests.get_label(at.button,"运行并保存 MC").disabled)
            self.assertEqual(len(at.get("plotly_chart")),0)
            at.checkbox(key="user_rv_distribution_prior").uncheck().run()
            self.assertEqual(at.number_input(key="user_rv").value,42.)
            self.assertEqual(at.number_input(key="user_rv_error").value,3.)
            self.assertFalse(any("Session State API" in w.value for w in at.warning))
            self.assertIsNone(at.session_state["final_rv"])
            compute.assert_not_called();query.assert_not_called()
        self.assertEqual(len(at.exception),0)

    def test_solar_change_updates_prior_and_requires_readoption(self):
        at=self.ready();at.checkbox(key="user_rv_distribution_prior").check().run()
        app_tests.get_label(at.button,"明确采用当前 RV").click().run()
        old=at.session_state["final_rv"]["value"]
        at.selectbox(key="solar_vlsr").select("iau1985").run()
        self.assertTrue(app_tests.get_label(at.button,"运行并保存 MC").disabled)
        self.assertTrue(any("重新明确采用" in w.value for w in at.warning))
        app_tests.get_label(at.button,"明确采用当前 RV").click().run()
        self.assertNotEqual(at.session_state["final_rv"]["value"],old)
        self.assertEqual(at.session_state["final_rv"]["error"],120.)
        self.assertEqual(at.session_state["final_rv"]["prior"]["solar_total_velocity_kms"][1],232.24)
        self.assertEqual(len(at.exception),0)

    def test_gaia_selection_is_respected_and_prior_never_enters_average(self):
        at=self.ready();at.checkbox(key="user_rv_distribution_prior").check().run()
        at.selectbox(key="rv_adopt_method").select("采用某一条测量").run()
        app_tests.get_label(at.button,"明确采用当前 RV").click().run()
        self.assertFalse(at.session_state["final_rv"].get("is_prior",False))
        self.assertEqual(at.session_state["final_rv"]["records"][0]["survey"],"Gaia")
        at.run();self.assertEqual(at.selectbox(key="rv_adopt_method").value,"采用某一条测量")
        at.selectbox(key="rv_adopt_method").select("全部独立有效测量平均").run()
        app_tests.get_label(at.button,"明确采用当前 RV").click().run()
        self.assertEqual(len(at.session_state["final_rv"]["records"]),1)
        self.assertEqual(at.session_state["final_rv"]["records"][0]["survey"],"Gaia")
        at.checkbox(key="user_rv_distribution_prior").uncheck().run()
        self.assertEqual(at.selectbox(key="rv_adopt_method").value,"全部独立有效测量平均")
        self.assertEqual(at.session_state["final_rv"]["records"][0]["survey"],"Gaia")
        self.assertEqual(len(at.exception),0)

    def test_config_and_saved_result_explicitly_identify_prior(self):
        at=self.ready(no_rv=True);at.checkbox(key="user_rv_distribution_prior").check().run()
        app_tests.get_label(at.button,"明确采用当前 RV").click().run()
        with patch("sdw.storage.start_job",side_effect=ValueError("synthetic config capture only")) as starter:
            app_tests.get_label(at.button,"运行并保存 MC").click().run()
            c=starter.call_args.args[0]
        self.assertTrue(c["final_rv"]["is_prior"]);self.assertEqual(c["rv_records"],[])
        at.session_state["_memory_result"]=synthetic_result(c);at.session_state["_memory_view"]=True
        at.run()
        self.assertTrue(any("当前结果采用 RV distribution prior" in info.value for info in at.info))
        self.assertEqual(len(at.exception),0)


if __name__=="__main__":unittest.main(verbosity=2)
