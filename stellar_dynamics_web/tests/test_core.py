import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from sdw.paths import APP, RUNTIME, PROJECT, RUNS
from sdw.common import read_json, source_id, verify_originals, fingerprint, write_json
from sdw.catalogs import search_gaia, parse_response, CatalogError, vizier_query
from sdw.distances import gaia_distance, zero_point, custom_distance, quantile_distance, external_distances, sample_quantiles
from sdw.sampling import generate_samples, covariance
from sdw.rv import record, adopt_rv, custom_rv, normalize_time, eligible_records, query_surveys
from sdw.science import phase_space, compute_shared, dynamics, actions, cal_xyz, cal_uvw, cal_vRvphivrvtheta
from sdw.potentials import model_spec, load_potential, SOLAR, MODELS, parse_custom
from sdw.storage import summarize, load_run, zip_run, import_run, validate_config
from sdw.plots import candidates, scatter, histogram, paired_values, export_plot
import unittest
from unittest.mock import patch
import ast
import io
import copy
import shutil
import zipfile
import numpy as np
import pandas as pd
import agama
from astropy.coordinates import SkyCoord
from astropy import units as u
from scipy.special import gammainc, gamma


def target():
    return read_json(APP/"examples/target_template.json")


SETTINGS={"periods":10.,"accuracy":1e-8,"max_time":20.,"clock":"legacy_clipped","chunk_size":16}


def config(n=8):
    t=target()
    return dict(target=t,distance_mode="用户自定义",branches=[custom_distance(1.,.1,.2)],n_samples=n,seed=42,
                final_rv={"value":35.,"error":1.},rv_records=[],potential=model_spec("McMillan2017"),
                solar=SOLAR["项目当前方案"],integration=SETTINGS,missing_correlations="error")


class FakeClient:
    def __init__(self,rows=None,fail=False,schema=None):
        self.rows=rows or []
        self.fail=fail
        self.custom_schema=schema
        self.calls=[]
    def schema(self,table):
        self.calls.append(table)
        if self.fail:
            raise CatalogError("fixture service failure")
        if self.custom_schema is not None:
            return self.custom_schema
        return {k:{} for k in set(target())|{"r_lo_geo","r_med_geo","r_hi_geo","dist16","dist50","dist84"}}
    def query(self,query,**kw):
        self.calls.append(query)
        if self.fail:
            raise CatalogError("fixture service failure")
        return {"status":"ok" if self.rows else "no_match","rows":self.rows,"table_query":query}


class QueryTests(unittest.TestCase):
    def test_exact_id_never_float(self):
        sid="5853498713190525697"
        self.assertEqual(source_id(sid),sid)
        with self.assertRaises(ValueError):source_id(float(sid))
        with self.assertRaises(ValueError):source_id("5.853498713190525697e18")
        xml=f'''<VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE>
        <FIELD ID="SOURCE_ID" name="source_id" datatype="long"/><DATA><TABLEDATA><TR><TD>{sid}</TD></TR></TABLEDATA></DATA>
        </TABLE></RESOURCE></VOTABLE>'''
        self.assertEqual(parse_response(xml.encode())[0]["source_id"],sid)

    def test_id_and_multiple_cone_candidates(self):
        t=target();t2=dict(t,source_id="900000000000000002",ra=180.0001)
        client=FakeClient([t,t2])
        res=search_gaia("DR3",ra=180.,dec=30.,radius=2.,epoch=2016.,client=client)
        self.assertEqual(len(res["rows"]),2)
        self.assertGreater(res["rows"][1]["match_separation_arcsec"],0)
        by_id=search_gaia("DR3",sid=t["source_id"],client=FakeClient([t]))
        self.assertIn("source_id="+t["source_id"],by_id["table_query"])

    def test_version_failure_does_not_fallback(self):
        client=FakeClient(schema={})
        with self.assertRaises(CatalogError):search_gaia("DR4",sid=target()["source_id"],client=client)
        self.assertEqual(client.calls,["gaiadr4.gaia_source"])

    def test_overflow_and_html_not_success(self):
        for content in [b'<html>maintenance</html>',b'<VOTABLE><RESOURCE><INFO name="QUERY_STATUS" value="OVERFLOW"/></RESOURCE></VOTABLE>']:
            with self.assertRaises(CatalogError):parse_response(content)
    def test_vizier_equinox_serialization(self):
        xml=b'''<VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE name="fixture/table">
        <FIELD name="Source" datatype="long"/><DATA><TABLEDATA><TR><TD>5853498713190525697</TD></TR></TABLEDATA></DATA>
        </TABLE></RESOURCE></VOTABLE>'''
        with patch("sdw.catalogs.get_bounded",return_value=xml) as http:
            result=vizier_query("fixture/table",{"-c":"180.00000000+30.00000000","-c.eq":"ICRS","-c.rs":"2"},refresh=True)
        params=http.call_args.args[1]
        self.assertEqual(params["-c.eq"],"2000")
        self.assertNotEqual(params["-c"],"180.00000000+30.00000000")
        self.assertEqual(result["rows"][0]["Source"],"5853498713190525697")

    def test_partial_distance_service_failure(self):
        row=dict(source_id=target()["source_id"],r_lo_geo=800,r_med_geo=1000,r_hi_geo=1400)
        result=external_distances(target()["source_id"],clients={"bj":FakeClient([row]),"sh":FakeClient(fail=True)})
        self.assertEqual([x["status"] for x in result],["ok","request_failed"])
        self.assertAlmostEqual(result[0]["error_minus"],.2)
        self.assertAlmostEqual(result[0]["error_plus"],.4)

    def test_both_bj_types_use_one_query_and_keep_separate_quantiles(self):
        sid=target()["source_id"]
        row=dict(source_id=sid,r_lo_geo=800,r_med_geo=1000,r_hi_geo=1400,
                 r_lo_photogeo=950,r_med_photogeo=1200,r_hi_photogeo=1600)
        client=FakeClient([row],schema={k:{} for k in row})
        result=external_distances(sid,"both",clients={"bj":client,"sh":FakeClient(fail=True)})
        self.assertEqual([d["key"] for d in result],["bj2021_geo","bj2021_photogeo","starhorse"])
        self.assertEqual([d["status"] for d in result],["ok","ok","request_failed"])
        self.assertEqual(sum(call.startswith("SELECT") for call in client.calls),1)
        self.assertEqual([d["p50"] for d in result[:2]],[1.,1.2])
        self.assertAlmostEqual(result[0]["error_minus"],.2)
        self.assertAlmostEqual(result[1]["error_minus"],.25)
        self.assertAlmostEqual(result[1]["error_plus"],.4)
        row["r_med_photogeo"]=None
        partial=external_distances(sid,"both",clients={"bj":client,"sh":FakeClient()})
        self.assertEqual([d["status"] for d in partial],["ok","invalid_data","no_match"])
        self.assertEqual(partial[1]["raw"]["source_id"],sid)

    def test_both_bj_types_from_same_cds_mirror_row(self):
        sid=target()["source_id"]
        row=dict(Source=sid,b_rgeo=800,rgeo=1000,B_rgeo=1400,b_rpgeo=950,rpgeo=1200,B_rpgeo=1600)
        response=dict(rows=[row],schema={k:{"unit":"pc"} for k in row},status="ok")
        with patch("sdw.distances.TapClient",side_effect=[FakeClient(fail=True),FakeClient()]),patch("sdw.distances.vizier_query",return_value=response) as mirror:
            result=external_distances(sid,"both",position_target=target())
        self.assertEqual([d["status"] for d in result],["ok","ok","no_match"])
        self.assertEqual([d["p50"] for d in result[:2]],[1.,1.2])
        self.assertTrue(all(d["table"]=="I/352/gedr3dis" for d in result[:2]))
        mirror.assert_called_once()

    def test_partial_rv_failure(self):
        with patch("sdw.rv.gaia_epochs",return_value={"records":[],"status":"no_public_epochs"}),patch("sdw.lamost.lamost_rv",side_effect=CatalogError("fixture failure")):
            result=query_surveys(["Gaia","LAMOST"],target())
        self.assertEqual(result["Gaia"]["status"],"ok")
        self.assertEqual(result["LAMOST"]["status"],"request_failed")
        self.assertEqual(len(result["Gaia"]["records"]),1)


class RVTests(unittest.TestCase):
    def rows(self):
        return [record("T","v1","star","1",10,2),record("T","v1","star","2",20,1)]
    def test_means_and_errors(self):
        rows=self.rows();ids=[r["record_id"] for r in rows]
        a=adopt_rv(rows,"selected",ids,"arithmetic")
        w=adopt_rv(rows,"selected",ids,"inverse_variance")
        self.assertEqual(a["value"],15)
        self.assertAlmostEqual(a["error"],np.sqrt(5)/2)
        self.assertEqual(w["value"],18)
        self.assertAlmostEqual(w["error"],1/np.sqrt(1.25))
        self.assertGreater(w["reduced_chi2"],3)
    def test_missing_error_and_no_time(self):
        r=custom_rv(-10,1)
        self.assertIsNone(r["time_mjd_utc"])
        self.assertEqual(adopt_rv([r],"single",[r["record_id"]])["value"],-10)
        r["rv_error"]=None
        with self.assertRaises(ValueError):adopt_rv([r],"single",[r["record_id"]])
        self.assertEqual(eligible_records([r]),[])
    def test_duplicates_and_coadds(self):
        a,b=self.rows();coadd=record("T","v1","star","coadd",15,1,kind="combined")
        self.assertEqual(len(eligible_records([a,a,b,coadd])),2)
        with self.assertRaises(ValueError):adopt_rv([a,coadd],"selected",[a["record_id"],coadd["record_id"]])
    def test_time_scales_and_reference(self):
        a=normalize_time("2024-01-01T00:00:00","isot","utc")
        b=normalize_time(60310,"mjd","utc")
        self.assertAlmostEqual(a["time_mjd_utc"],b["time_mjd_utc"])
        c=normalize_time(2459000,"jd","tcb","barycentric")
        self.assertIsNone(c["time_mjd_utc"])
        self.assertEqual(c["time_plot_group"],"BJD TCB")


class SamplingTests(unittest.TestCase):
    def test_zero_point_once_release(self):
        t=target();raw=t["parallax"];z=zero_point(t)
        self.assertEqual(t["parallax"],raw)
        self.assertAlmostEqual(z["corrected_parallax_mas"],raw-z["zero_point_mas"])
        t.update(release="DR4",tentative_parallax_bias=-.02)
        self.assertAlmostEqual(zero_point(t)["corrected_parallax_mas"],1.02)
        del t["tentative_parallax_bias"]
        self.assertEqual(zero_point(t)["status"],"unavailable")
    def test_zero_point_dr3_package_and_dr4_field_are_separate(self):
        t=target()
        with patch("zero_point.zpt.load_tables") as tables,patch("zero_point.zpt.get_zpt",return_value=-.03) as package:
            z=zero_point(t)
            self.assertEqual(z["zero_point_mas"],-.03)
            self.assertAlmostEqual(z["corrected_parallax_mas"],1.03)
            tables.assert_called_once()
            package.assert_called_once_with(13.,1.5,np.nan,25.,31,_warnings=False)
            t.update(release="DR4",tentative_parallax_bias=.02)
            z=zero_point(t)
            self.assertEqual(z["zero_point_mas"],.02)
            self.assertAlmostEqual(z["corrected_parallax_mas"],.98)
            self.assertEqual(package.call_count,1)
    def test_gaia_inverse_preview_1000_and_reproducibility(self):
        t=target();d=gaia_distance(t,preview_seed=123)
        self.assertEqual(d,gaia_distance(t,preview_seed=123))
        self.assertEqual(d["preview_n_samples"],1000)
        self.assertEqual(d["preview_n_valid"],1000)
        self.assertEqual(d["preview_n_failed"],0)
        self.assertEqual(d["inference"],"inverse_mc")
        self.assertNotIn("prior_length_kpc",d)
        self.assertNotEqual(d["p50"],gaia_distance(t,preview_seed=124)["p50"])
        p=d["zero_point"]["corrected_parallax_mas"];e=t["parallax_error"]
        # Independent analytic central quantiles for a high-S/N Gaussian parallax.
        from scipy.stats import norm
        expected=1/(p+e*norm.ppf([.84,.5,.16]))
        np.testing.assert_allclose([d["p16"],d["p50"],d["p84"]],expected,rtol=.015)
        self.assertAlmostEqual(d["error_minus"],d["p50"]-d["p16"])
        self.assertAlmostEqual(d["error_plus"],d["p84"]-d["p50"])
    def test_inverse_nonpositive_parallax_is_not_hidden(self):
        t=target();t.update(parallax=-.1,parallax_error=.2)
        d=gaia_distance(t)
        self.assertEqual(d["status"],"unavailable")
        self.assertIn("≤0",d["reason"])
        t.update(release="DR4",tentative_parallax_bias=0.,parallax=.02)
        d=gaia_distance(t)
        self.assertEqual(d["status"],"ok")
        self.assertGreater(d["preview_n_failed"],0)
        self.assertEqual(d["preview_n_valid"]+d["preview_n_failed"],1000)
        self.assertGreater(d["p16"],0)
        a,meta=generate_samples(t,d,{"value":35.,"error":1.},n=1000,seed=5)
        invalid=a["parallax_corrected_sample"]<=0
        self.assertTrue(invalid.any())
        self.assertEqual(len(a["sample_id"]),1000)
        self.assertTrue(np.isnan(a["distance"][invalid]).all())
        self.assertFalse(a["input_valid"][invalid].any())
        self.assertTrue((a["input_reason"][invalid]=="nonpositive_parallax").all())
        self.assertEqual(meta["nonpositive_parallax_samples"],int(invalid.sum()))
        self.assertFalse(meta["distance_preview_used_as_constraint"])
        np.testing.assert_allclose(a["distance"][~invalid],1/a["parallax_corrected_sample"][~invalid])
    def test_asymmetric_positive_sampling(self):
        d=custom_distance(1.,.2,.7)
        s=sample_quantiles(d,np.random.default_rng(42),60000)
        self.assertGreater(s.min(),0)
        np.testing.assert_allclose(np.percentile(s,[16,50,84]),[.8,1,1.7],rtol=.02)
    def test_gaia_joint_covariance(self):
        t=target();d=gaia_distance(t)
        a,meta=generate_samples(t,d,{"value":35.,"error":1.},n=40000,seed=42)
        cov,_=covariance(t);idx=[0,1,3,4];gain=cov[idx,2]/cov[2,2]
        dp=a["parallax_corrected_sample"]-d["zero_point"]["corrected_parallax_mas"]
        others=np.column_stack([a["delta_ra_star"],a["delta_dec"],a["pmra"]-t["pmra"],a["pmdec"]-t["pmdec"]])
        residual=others-dp[:,None]*gain
        expected=cov[np.ix_(idx,idx)]-np.outer(cov[idx,2],cov[2,idx])/cov[2,2]
        np.testing.assert_allclose(np.cov(residual,rowvar=False),expected,atol=.00008,rtol=.1)
        full=np.column_stack([others[:,:2],dp,others[:,2:]])
        np.testing.assert_allclose(np.cov(full,rowvar=False),cov,atol=.00008,rtol=.1)
        np.testing.assert_allclose(a["distance"],1/a["parallax_corrected_sample"])
        np.testing.assert_allclose(a["parallax_sample"]-a["parallax_corrected_sample"],d["zero_point"]["zero_point_mas"])
        np.testing.assert_allclose((a["ra"]-t["ra"])*3.6e6*np.cos(np.deg2rad(t["dec"])),a["delta_ra_star"],atol=2e-7)
    def test_external_distance_does_not_reuse_parallax(self):
        t=target();d=custom_distance(1,.1,.2)
        a,_=generate_samples(t,d,{"value":35.,"error":1.},n=100,seed=1)
        t.update(parallax=-9999,parallax_error=None)
        b,_=generate_samples(t,d,{"value":35.,"error":1.},n=100,seed=1)
        for k in a:np.testing.assert_array_equal(a[k],b[k])
    def test_missing_error_is_not_zero(self):
        t=target();t["pmra_error"]=None
        with self.assertRaises(ValueError):generate_samples(t,custom_distance(1,.1),{"value":35.,"error":1.},n=5)


class ScienceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.pot,cls.finder=load_potential(model_spec("McMillan2017"))
    def test_units_and_velocity_astropy(self):
        t=target();s,_=generate_samples(t,custom_distance(1,.1),{"value":35.,"error":1.},n=8)
        pv=phase_space(s,SOLAR["项目当前方案"])
        coord=SkyCoord(ra=s["ra"]*u.deg,dec=s["dec"]*u.deg,distance=s["distance"]*u.kpc,
                       pm_ra_cosdec=s["pmra"]*u.mas/u.yr,pm_dec=s["pmdec"]*u.mas/u.yr,radial_velocity=s["rv"]*u.km/u.s)
        v=coord.galactic.velocity.d_xyz.to_value(u.km/u.s).T+np.array([11.1,245.34,7.25])
        np.testing.assert_allclose(pv[:,3:],v,atol=3e-4)
        x,y,z=cal_xyz(dsun0=np.array([0.]),gl0=0.,gb0=0.,d0=8.21,z0=.0208)
        np.testing.assert_allclose([x[0],y[0],z[0]],[-8.21,0,.0208])
    def test_pricewhelan2022_force_and_actions(self):
        spec=model_spec("PriceWhelan2022")
        p,f=load_potential(spec)
        radii=np.array([.5,1.,3.,8.21,20.,50.])
        G=agama.G
        disk=[(7.8723069987e9,1.5259431976529216),(-2.756252219443315e11,6.782764436261113),
              (3.206184188979487e11,5.894799616164217)]
        force=sum(-G*mass*radii/(radii**2+(scale+.20663742603550295)**2)**1.5 for mass,scale in disk)
        force-=G*5e9/(radii+1.)**2+G*1.8142e9/(radii+.0688867)**2
        x=radii/15.626
        force-=G*5.5427e11*(np.log1p(x)-x/(1+x))/radii**2
        actual=p.force(np.column_stack([radii,np.zeros((len(radii),2))]))[:,0]
        np.testing.assert_allclose(actual,force,rtol=1e-10)
        self.assertTrue(np.isfinite(np.sqrt(-radii*actual)).all())
        self.assertTrue(np.isfinite(f([-8.21,0,.0208,11.1,180.,7.25])).all())
    def test_shared_samples_and_reproducibility(self):
        t=target();d=custom_distance(1,.1,.2);rv={"value":35.,"error":1.}
        s,_=generate_samples(t,d,rv,n=12,seed=2)
        a,stats=compute_shared(s,self.pot,self.finder,SOLAR["项目当前方案"],SETTINGS)
        s2,_=generate_samples(t,d,rv,n=12,seed=2)
        b,_=compute_shared(s2,self.pot,self.finder,SOLAR["项目当前方案"],SETTINGS)
        self.assertTrue(stats["same_inputs_verified"])
        for key in a:np.testing.assert_array_equal(a[key],b[key])
        np.testing.assert_array_equal(a["dyn_input_sha256"],a["action_input_sha256"])
        self.assertNotIn("action_jphi",a)
        pv = phase_space(s, SOLAR["项目当前方案"])
        native_actions = self.finder(pv)
        np.testing.assert_allclose(native_actions[:,2],-a["jphi"],atol=1e-8)
        np.testing.assert_allclose(native_actions[:,:2],np.column_stack([a["jr"],a["jz"]]),atol=1e-8)
    def test_unbound_retained(self):
        t=target();s,_=generate_samples(t,custom_distance(1,.1),{"value":2000.,"error":1.},n=2)
        r,stats=compute_shared(s,self.pot,self.finder,SOLAR["项目当前方案"],SETTINGS)
        self.assertEqual(stats["invalid_actions"],2)
        self.assertEqual(len(r["sample_id"]),2)
        self.assertTrue(np.isnan(r["jr"]).all())
        self.assertTrue(np.isfinite(r["E"]).all())
    def test_original_entry_bodies_same_fixed_inputs(self):
        # Extract ONLY function definitions; never execute top-level file readers/writers.
        from cal_orbit_agama import cal_orbit_agama
        t=target();d=1.;gal=SkyCoord(t["ra"]*u.deg,t["dec"]*u.deg).galactic
        draws=np.random.default_rng(2026).normal(size=(4,5))
        globals0=dict(np=np,ar=np.array,nrand=5,dsun=np.array([d]),d_err=np.array([.05]),
                      gl=np.array([gal.l.deg]),gb=np.array([gal.b.deg]),ra=np.array([t["ra"]]),dec=np.array([t["dec"]]),
                      pmra=np.array([t["pmra"]]),pmdec=np.array([t["pmdec"]]),pmra_err=np.array([.08]),pmdec_err=np.array([.08]),
                      rv=np.array([35.]),rv_err=np.array([1.]),d0=8.21,z0=.0208,vlsr=233.1,pot=self.pot,actFinder=self.finder,
                      cal_xyz=cal_xyz,cal_uvw=cal_uvw,cal_vRvphivrvtheta=cal_vRvphivrvtheta,cal_orbit_agama=cal_orbit_agama)
        outputs=[]
        for filename,func in [("dyn_agama_MC.py","cal_orbit"),("Action_agama_MC.py","cal_action")]:
            tree=ast.parse((PROJECT/filename).read_text())
            body=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name==func]
            ns=dict(globals0)
            exec(compile(ast.Module(body=body,type_ignores=[]),filename,"exec"),ns)
            # Inject the exact nonzero-error draws in each original entry body;
            # a seed alone would not prove input equality.
            with patch("numpy.random.randn",side_effect=[row.copy() for row in draws]):
                outputs.append(ns[func](0)[1])
        s=dict(sample_id=np.arange(5),input_valid=np.ones(5,dtype=bool),input_reason=np.full(5,"ok"),
               ra=np.full(5,t["ra"]),dec=np.full(5,t["dec"]),l=np.full(5,gal.l.deg),b=np.full(5,gal.b.deg),
               distance=d+.05*draws[0],rv=35.+draws[1],pmra=t["pmra"]+.08*draws[2],pmdec=t["pmdec"]+.08*draws[3])
        r,_=compute_shared(s,self.pot,self.finder,SOLAR["项目当前方案"],SETTINGS)
        from sdw.fields import DYNAMICS
        np.testing.assert_allclose([np.median(r[k]) for k in DYNAMICS],outputs[0],rtol=1e-10,atol=1e-9)
        np.testing.assert_allclose([np.median(r[k]) for k in ["jr","jz"]],outputs[1],rtol=1e-10,atol=1e-9)
    def test_potential_models_and_mw2014_analytic_force(self):
        for name in MODELS:
            p,f=load_potential(model_spec(name))
            self.assertTrue(np.isfinite(p.force([8.,0,0])).all())
        p,_=load_potential(model_spec("MWPotential2014"))
        radii=np.array([1.,3.,8.,20.,50.])
        G=agama.G
        bulge_mass=2*np.pi*2.22694e8*1.9**1.2*gamma(.6)*gammainc(.6,(radii/1.9)**2)
        x=radii/16
        halo_mass=4*np.pi*8.48683e6*16**3*(np.log1p(x)-x/(1+x))
        force=-G*(bulge_mass+halo_mass)/radii**2-G*6.819386e10*radii/(radii**2+(3.+.28)**2)**1.5
        np.testing.assert_allclose(p.force(np.column_stack([radii,np.zeros((len(radii),2))]))[:,0],force,rtol=2e-4)
    def test_custom_model_limit(self):
        spec=model_spec("自定义",(APP/"examples/custom_potential.ini").read_text())
        load_potential(spec)
        load_potential(model_spec("自定义","[Potential]\ntype=Plummer\nmass=1e9\nscaleRadius=1"))
        with self.assertRaises(ValueError):parse_custom("[Potential]\ntype=Logarithmic\nfile=/tmp/foo")


class ResultTests(unittest.TestCase):
    def test_summary_and_joint_nan_filter(self):
        s={"E":np.array([1.,2.,3.,np.nan]),"sample_id":np.arange(4)}
        summary=summarize(s,"test").iloc[0]
        self.assertEqual(summary.n_valid,3)
        self.assertAlmostEqual(summary.error_minus,.68)
        self.assertAlmostEqual(summary.error_plus,.68)
        self.assertAlmostEqual(summary.error,.68)
        df=pd.DataFrame(dict(sample_id=[10,20,30],E=[1,np.nan,3],jr=[np.nan,2,4]))
        p=paired_values(df,"E","jr")
        self.assertEqual(p.sample_id.tolist(),[30])
        self.assertEqual(len(scatter({"test":df},"E","jr").data[0].x),1)
        with self.assertRaises(ValueError):histogram({"test":df},"__import__('os')")
    def test_summary_order_asymmetric_errors_and_undefined_values(self):
        frame=summarize(dict(E=[1.,2.,10.,np.nan],jr=[np.nan]*4),"custom")
        self.assertEqual(frame.columns.tolist(),["variable","p50","error_minus","error_plus","error","p16","p84",
                                                "meaning","unit","distance_source","aliases","n_valid","n_total","status"])
        energy=frame.set_index("variable").loc["E"]
        np.testing.assert_allclose(energy[["p50","error_minus","error_plus","error"]].to_numpy(dtype=float),[2.,.68,5.44,3.06])
        self.assertEqual(energy.n_valid,3)
        self.assertEqual(energy.n_total,4)
        missing=frame.set_index("variable").loc["jr"]
        self.assertEqual(missing.n_valid,0)
        self.assertTrue(missing[["p50","error_minus","error_plus","error"]].isna().all())
        self.assertNotEqual(missing.status,"ok")
        exported=pd.read_csv(io.StringIO(frame.to_csv(index=False)))
        self.assertEqual(exported.columns.tolist(),frame.columns.tolist())
    def test_load_legacy_summary_updates_view_without_rewriting_files(self):
        import tempfile
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            path=Path(tmp)
            write_json(path/"config.json",dict(target={"source_id":"5853498713190525697"}))
            write_json(path/"status.json",dict(state="complete"))
            samples=pd.DataFrame(dict(sample_id=[30,10,20],source_id=["5853498713190525697"]*3,
                                      E=[1.,2.,10.],jphi=[10.,20.,30.],action_jphi=[-10.,-20.,-30.]))
            sample_file=path/"5853498713190525697_samples_custom.parquet"
            samples.to_parquet(sample_file,index=False)
            summary_file=path/"5853498713190525697_summary_custom.csv"
            summary_file.write_text(
                "variable,meaning,unit,p16,p50,p84,error_lo,error_hi,n_valid,n_total,status,interval\n"
                "E,energy,(km/s)^2,1.32,2,7.44,0.68,5.44,3,3,ok,legacy interval\n"
                "action_jphi,native Lz,kpc km/s,-26.8,-20,-13.2,6.8,6.8,3,3,ok,legacy interval\n"
            )
            before={file.name:file.read_bytes() for file in path.iterdir()}
            result=load_run(path)
            summary=result["summaries"]["custom"]
            self.assertEqual(summary.columns[:7].tolist(),["variable","p50","error_minus","error_plus","error","p16","p84"])
            self.assertNotIn("interval",summary)
            self.assertNotIn("error_lo",summary)
            self.assertNotIn("error_hi",summary)
            self.assertAlmostEqual(summary.iloc[0].error_minus,.68)
            self.assertAlmostEqual(summary.iloc[0].error_plus,5.44)
            self.assertEqual(summary.variable.tolist(),["E"])
            self.assertEqual(candidates(result["samples"]),["E","jphi"])
            self.assertAlmostEqual(summary.iloc[0].error,3.06)
            pd.testing.assert_frame_equal(result["samples"]["custom"],samples)
            self.assertEqual({file.name:file.read_bytes() for file in path.iterdir()},before)
    def test_integrity(self):
        self.assertTrue(verify_originals()["ok"])
    def test_job_snapshot_does_not_mutate_configuration(self):
        from sdw.storage import start_job,current_job,LOCK
        from unittest.mock import Mock
        import os
        import threading
        c=config(2)
        raw=RUNTIME/"cache"/"fixture_snapshot.response"
        raw.write_text("fixture raw response")
        c["target"]["query_provenance"]={"raw_file":str(raw)}
        digest=fingerprint(c)
        # Popen.wait() returns an integer, not another auto-created Mock.
        process=Mock(pid=os.getpid(),wait=Mock(return_value=0))
        with patch("sdw.storage.subprocess.Popen",return_value=process):
            path=start_job(c)
        for thread in threading.enumerate():
            if thread.name=="stellar-worker-"+path.name:
                thread.join(timeout=5)
                self.assertFalse(thread.is_alive())
        try:
            self.assertEqual(fingerprint(c),digest)
            saved=read_json(path/"config.json")
            self.assertEqual(saved["config_fingerprint"],digest)
            self.assertIn("run_raw_file",saved["target"]["query_provenance"])
            self.assertNotIn("run_raw_file",c["target"]["query_provenance"])
        finally:
            write_json(path/"status.json",dict(state="complete",fraction=1,message="snapshot unit test; no scientific calculation"))
            current_job()
            shutil.rmtree(path)
    def test_all_requires_10000(self):
        c=config();c["distance_mode"]="all"
        with self.assertRaises(ValueError):validate_config(c)
    def test_zip_path_traversal(self):
        b=io.BytesIO()
        with zipfile.ZipFile(b,"w") as z:z.writestr("../evil.json","{}")
        with self.assertRaises(ValueError):import_run(b.getvalue())


if __name__=="__main__":
    unittest.main(verbosity=2)
