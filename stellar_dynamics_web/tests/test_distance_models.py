"""Distance units, distribution semantics, retained failures and UI dispatch."""
import io
import sys
import unittest
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from sdw.paths import APP,PROJECT
from sdw.distance_models import normal_distance,lognormal_distance,modulus_distance,sample_custom,LN10
from sdw.distances import custom_distance,sample_quantiles
from sdw.sampling import generate_samples,covariance
from sdw.storage import summarize
from sdw.plots import candidates,histogram
from tests.test_core import target
from tests import test_app as app_tests
import numpy as np
import pandas as pd
from scipy.special import ndtri
from astropy.coordinates import Distance
import astropy.units as u


def draw(distance,n=10000,seed=12):
    return generate_samples(target(),distance,dict(value=35.,error=1.),n=n,seed=seed)


class DistanceModelTests(unittest.TestCase):
    def test_modulus_formula_matches_original_comments_and_astropy(self):
        for file in ("dyn_agama_MC.py","Action_agama_MC.py"):
            text=(PROJECT/file).read_text()
            self.assertIn("# dmodk = dmod[n] + np.random.randn(nrand) * dmoderr[n]",text)
            self.assertIn("# dsunk = 10 ** ((dmodk + 5) / 5) /1e3",text)
        values=np.array([-5.,0.,5.,10.,15.,20.])
        np.testing.assert_allclose(10**((values-10)/5),Distance(distmod=values*u.mag).to_value(u.kpc),rtol=2e-15)
        spec=modulus_distance(10.,.2)
        np.testing.assert_allclose([spec[k] for k in ("p16","p50","p84")],10**((10+.2*ndtri([.16,.5,.84])-10)/5))
        self.assertAlmostEqual(spec["p50"],1.)
        self.assertGreater(spec["error_plus"],spec["error_minus"])

    def test_modulus_draws_exactly_follow_original_formula(self):
        z=np.array([-2.,-1.,0.,1.,2.]);mu=12.;sigma=.3
        class FixedNormals:
            def normal(self,mean,error,n):return mean+error*z
        fields,meta=sample_custom(modulus_distance(mu,sigma),FixedNormals(),len(z))
        expected_mu=mu+sigma*z
        np.testing.assert_array_equal(fields["distance_modulus"],expected_mu)
        np.testing.assert_allclose(fields["distance"],10**((expected_mu+5)/5)/1e3,rtol=2e-15)
        self.assertEqual(meta["n_invalid"],0)

    def test_log_parameters_match_linear_mean_and_standard_deviation_exactly(self):
        spec=lognormal_distance(2.,.8);p=spec["model_parameters"]
        mean_ln=p["mean_ln_kpc"];var=p["sigma_ln_distance"]**2
        self.assertAlmostEqual(np.exp(mean_ln+var/2),2.,places=14)
        self.assertAlmostEqual(np.sqrt(np.expm1(var)*np.exp(2*mean_ln+var)),.8,places=14)
        self.assertLess(spec["p50"],2.)
        self.assertNotEqual(spec["error_minus"],spec["error_plus"])
        fields,_=sample_custom(spec,np.random.default_rng(42),100000)
        self.assertAlmostEqual(fields["distance"].mean(),2.,delta=.012)
        self.assertAlmostEqual(fields["distance"].std(),.8,delta=.012)
        np.testing.assert_allclose(np.log10(fields["distance"]),(fields["distance_modulus"]-10)/5,atol=2e-16)

    def test_log_and_equivalent_modulus_share_every_input_sample(self):
        spec=lognormal_distance(1.3,.4);p=spec["model_parameters"]
        equivalent=modulus_distance(p["mean_modulus_mag"],p["sigma_modulus_mag"])
        a,_=draw(spec);b,_=draw(equivalent)
        for key in a:np.testing.assert_array_equal(a[key],b[key])
        np.testing.assert_array_equal(a["sample_id"],np.arange(10000))

    def test_normal_draws_remain_gaussian_and_nonpositive_rows_are_retained(self):
        spec=normal_distance(.1,.5);a,meta=draw(spec)
        raw=a["distance_raw_sample"];bad=raw<=0
        self.assertTrue(bad.any());self.assertEqual(len(raw),10000)
        self.assertAlmostEqual(raw.mean(),.1,delta=.015)
        self.assertAlmostEqual(raw.std(),.5,delta=.015)
        self.assertTrue(np.isnan(a["distance"][bad]).all())
        self.assertTrue(np.isnan(a["distance_modulus"][bad]).all())
        self.assertTrue((a["input_reason"][bad]=="nonpositive_distance").all())
        self.assertTrue((~a["input_valid"][bad]).all())
        self.assertEqual(meta["custom_distance_model"]["n_invalid"],int(bad.sum()))
        self.assertAlmostEqual(bad.mean(),spec["expected_invalid_fraction"],delta=.015)
        np.testing.assert_allclose(np.percentile(a["distance"][~bad],[16,50,84]),[spec[k] for k in ("p16","p50","p84")],atol=.025)

    def test_external_custom_modes_do_not_reuse_gaia_parallax(self):
        t=target();modified=dict(t,parallax=-9999.,parallax_error=None)
        for spec in (normal_distance(1,.1),lognormal_distance(1,.1),modulus_distance(10.,.2)):
            a,_=generate_samples(t,spec,dict(value=35.,error=1.),n=16,seed=15)
            b,_=generate_samples(modified,spec,dict(value=35.,error=1.),n=16,seed=15)
            for key in a:np.testing.assert_array_equal(a[key],b[key])

    def test_legacy_distribution_and_random_stream_are_preserved(self):
        spec=custom_distance(1.,.1,.2);seed=12;n=100
        a,_=draw(spec,n=n,seed=seed)
        rng=np.random.default_rng(seed);t=target()
        cov,_=covariance(t,names=["ra","dec","pmra","pmdec"])
        rng.multivariate_normal([0,0,t["pmra"],t["pmdec"]],cov,size=n,check_valid="raise")
        expected=sample_quantiles(spec,rng,n)
        np.testing.assert_array_equal(a["distance"],expected)
        np.testing.assert_array_equal(a["rv"],rng.normal(35.,1.,n))
        self.assertNotIn("distance_modulus",a)

    def test_reproducibility_fields_summaries_and_parquet(self):
        spec=modulus_distance(12.,.3);a,_=draw(spec);b,_=draw(spec)
        for key in a:np.testing.assert_array_equal(a[key],b[key])
        summary=summarize(a,"custom").set_index("variable")
        for key in ("distance","distance_raw_sample","distance_modulus","log10_distance"):
            self.assertEqual(summary.loc[key,"n_valid"],10000)
            self.assertIn(key,candidates({"custom":pd.DataFrame(a)}))
        stream=io.BytesIO();pd.DataFrame(a).to_parquet(stream,index=False)
        stream.seek(0);pd.testing.assert_frame_equal(pd.read_parquet(stream),pd.DataFrame(a))
        fig=histogram({"custom":pd.DataFrame(a)},"dmod")
        self.assertIn("mag",fig.layout.xaxis.title.text)

    def test_invalid_parameters_and_numeric_overflow_are_not_hidden(self):
        for factory in (normal_distance,lognormal_distance,modulus_distance):
            for sigma in (0,-.1,np.nan,np.inf):
                with self.assertRaises(ValueError):factory(1.,sigma)
        for factory in (normal_distance,lognormal_distance):
            for value in (0,-1.,np.nan,np.inf):
                with self.assertRaises(ValueError):factory(value,.1)
        with self.assertRaises(ValueError):modulus_distance(np.nan,.1)
        # A broad modulus distribution can have extreme individual draws even
        # when its central interval remains representable. Keep those rows.
        spec=modulus_distance(10.,100.)
        class Extremes:
            def normal(self,*args):return np.array([10.,2000.,-2000.])
        fields,meta=sample_custom(spec,Extremes(),3)
        self.assertEqual(meta["n_invalid"],2)
        self.assertTrue(np.isnan(fields["distance"][[1,2]]).all())
        self.assertEqual(fields["distance_modulus"].tolist(),[10.,2000.,-2000.])


class DistanceInputUITests(unittest.TestCase):
    setUp=app_tests.AppTests.setUp
    empty_distances=staticmethod(app_tests.AppTests.empty_distances)
    app=app_tests.AppTests.app
    inject_target=app_tests.AppTests.inject_target

    def ready(self):
        at=self.app()
        app_tests.get_label(at.selectbox,"距离来源").select("用户自定义").run()
        at=self.inject_target(at)
        app_tests.get_label(at.button,"明确采用当前 RV").click().run()
        return at

    def capture(self,at):
        with patch("sdw.storage.start_job",side_effect=ValueError("synthetic configuration capture only")) as starter:
            app_tests.get_label(at.button,"运行并保存 MC").click().run()
            self.assertEqual(starter.call_count,1)
            return starter.call_args.args[0]

    def test_input_modes_dispatch_parameters_and_preserve_catalogue_choices(self):
        at=self.ready();spec=self.capture(at)["branches"][0]
        self.assertEqual(spec["sampling_model"],"normal_distance")
        at.number_input(key="custom_distance_value").set_value(2.).run()
        at.number_input(key="custom_distance_sigma").set_value(.5).run()
        spec=self.capture(at)["branches"][0]
        self.assertEqual(spec["model_parameters"],dict(mean_kpc=2.,sigma_kpc=.5))
        at.selectbox(key="custom_distance_sampling").select("log（对数正态）").run()
        self.assertLess(self.capture(at)["branches"][0]["p50"],2.)
        self.assertTrue(any("均值" in c.value and "标准差" in c.value for c in at.caption))
        at.session_state["custom_distance_error_lo"] = .2
        at.session_state["custom_distance_error_hi"] = .4
        at.selectbox(key="custom_distance_sampling").select("非对称分位数（P16/P50/P84）").run()
        self.assertEqual(at.number_input(key="custom_distance_error_minus").value,.2)
        self.assertEqual(at.number_input(key="custom_distance_error_plus").value,.4)
        self.assertIn("距离 error_minus [kpc]",[metric.label for metric in at.metric])
        self.assertIn("距离 error_plus [kpc]",[metric.label for metric in at.metric])
        self.assertNotIn("sampling_model",self.capture(at)["branches"][0])
        at.radio(key="custom_distance_input_type").set_value("距离模数与误差").run()
        at.number_input(key="custom_distance_modulus").set_value(15.).run()
        at.number_input(key="custom_distance_modulus_error").set_value(.3).run()
        cfg=self.capture(at);spec=cfg["branches"][0]
        self.assertAlmostEqual(spec["p50"],10.)
        self.assertEqual(spec["sampling_model"],"normal_distance_modulus")
        self.assertEqual(cfg["distance_adoption"]["input_definition"]["value_mag"],15.)
        self.assertNotIn("距离采样形式",[s.label for s in at.selectbox])
        self.external_query.assert_not_called();self.link_query.assert_not_called()
        self.assertEqual(len(at.exception),0)

    def test_changing_distribution_marks_results_stale_without_starting_mc(self):
        from tests.test_memory_results import synthetic_result
        at=self.ready();cfg=self.capture(at)
        result=synthetic_result(cfg)
        at.session_state["_memory_result"]=result;at.session_state["_memory_view"]=True
        with patch("sdw.storage.start_job") as compute,patch("sdw.memory_jobs.start_mc") as memory:
            at.run();self.assertTrue(any("结果对应当前配置" in s.value for s in at.success))
            at.selectbox(key="custom_distance_sampling").select("log（对数正态）").run()
            self.assertTrue(any("此读取结果不对应当前参数设置" in s.value for s in at.warning))
            compute.assert_not_called();memory.assert_not_called()
        self.assertEqual(len(at.exception),0)


if __name__=="__main__":unittest.main(verbosity=2)
