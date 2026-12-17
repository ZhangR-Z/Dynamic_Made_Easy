"""Synthetic boundary/logic checks; these fixtures are not stellar conclusions."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import copy
import io
import tempfile
import unittest
from dataclasses import replace
from unittest.mock import patch
import numpy as np
import pandas as pd
from sdw.paths import APP,RUNTIME
from sdw.common import read_json,write_json,verify_originals,fingerprint
from sdw.substructure.registry import CRITERIA,BY_ID,STRUCTURES,Criterion,logic_hash
from sdw.substructure.criteria import evaluate_expression,logical_and,logical_or,polygon_contains
from sdw.substructure.evaluator import evaluate
from sdw.substructure.reference_frame import (angular_momenta,sgr_latitude,adapt_features,observation_frame,
    observation_digest,same_analysis_profile,reference_profile,SOLAR,INTEGRATION)
from sdw.substructure.chemistry import chemical_samples,chemistry_key
from sdw.substructure.cache import feature_key,evaluation_key,save_presentation,load_evaluation,feature_path
from sdw.substructure.plotting import criterion_plot,boundaries
from sdw.substructure.references import REFERENCES,labels


def decision(cid,**columns):
    return evaluate_expression(BY_ID[cid].expression,pd.DataFrame(columns)).tolist()


def observation_fixture(n=4):
    return pd.DataFrame(dict(sample_id=np.arange(n),ra=np.full(n,184.9),dec=np.full(n,-12.3),distance=np.full(n,1.2),
        pmra=np.linspace(-2,2,n),pmdec=np.full(n,3.),rv=np.full(n,-100.),source_id=["2546607403970841472"]*n))


def computed_fixture(n=4):
    f,_=observation_frame(observation_fixture(n))
    for k,v in dict(x=-8.,y=0.,z=.2,vx=0.,vy=200.,vz=10.,E=-150000.,jphi=1600.,circ=.8,jr=10.,jz=80.,ec=.3,rperi=7.,rapo=9.).items():f[k]=v
    return f


class SubstructureTests(unittest.TestCase):
    def test_exact_registry_and_traceability(self):
        self.assertEqual(len(CRITERIA),len({c.criterion_id for c in CRITERIA}))
        self.assertEqual(set(STRUCTURES),{c.structure_id for c in CRITERIA})
        for c in CRITERIA:
            self.assertTrue(c.formula);self.assertTrue(c.criterion_version);self.assertTrue(c.primary_references)
            for key in c.primary_references+c.compilation_references:
                self.assertIn(key,REFERENCES)
                for field in ("authors","year","title","doi","ads_bibcode","url","reference_role"):self.assertTrue(REFERENCES[key][field])
        self.assertEqual(BY_ID["gse_li24"].primary_references,("feuillet2020","wu2022"))
        self.assertEqual(BY_ID["pontus_li24"].primary_references,("horta2023","malhan2022"))
        self.assertIn("Roelenga",str(REFERENCES["koppelman2019a"]))
        self.assertIn("Price-Whelan",str(REFERENCES["koppelman2019b"]))
        for c in CRITERIA:
            if "li24" in c.criterion_id:self.assertEqual(c.compilation_references,("li2024",))

    def test_three_value_truth_tables(self):
        a=np.array([0,1,-1,1,-1,0,-1]);b=np.array([-1,-1,-1,1,1,0,0])
        self.assertEqual(logical_and(a,b).tolist(),[0,-1,-1,1,-1,0,0])
        self.assertEqual(logical_or(a,b).tolist(),[-1,1,-1,1,1,0,-1])

    def test_gse_strict_boundaries_and_same_draw_conjunction(self):
        self.assertEqual(decision("gse_li24",abs_jphi=[0,499,500,0,0,0],Jr=[901,2499,1500,900,2500,1500],r_apo=[39,39,39,39,39,40]),[1,1,0,0,0,0])
        # Marginal passes are not multiplied: none of these rows passes jointly.
        self.assertEqual(decision("gse_horta2023",abs_jphi=[0,600],E=[-100000,-130000]),[0,0])

    def test_high_eccentricity_requires_low_absolute_vphi_on_same_draw(self):
        frame = pd.DataFrame(dict(
            sample_id=range(8), x=-8., y=0., vx=0.,
            vy=[0.,99.,100.,-100.,-99.,np.nan,0.,np.nan],
            ecc=[.7,.70001,.8,.8,.8,.8,np.nan,.6],
        ))
        criterion = BY_ID["gse_eccentricity"]
        summary, flags, _ = evaluate(frame, criteria=[criterion])
        self.assertEqual(flags[criterion.criterion_id].tolist(),
                         ["false","true","false","false","true","false","false","false"])
        self.assertEqual(summary.N_hit.iloc[0], 2)
        self.assertEqual(summary.N_fail.iloc[0], 6)
        self.assertEqual(summary.fraction.iloc[0], .25)
        self.assertIn("Belokurov et al. (2018)", summary.reference.iloc[0])
        self.assertEqual(boundaries(criterion, "ecc", "vphi"), ([.7], [-100.,100.], []))

    def test_sequoia_thamnos_negative_circularity(self):
        self.assertEqual(decision("sequoia_li24_k19",eta=[-.5,.5,-.65,-.4],E=[-120000]*4),[1,0,0,0])
        self.assertEqual(decision("sequoia_horta2023_n20",eta=[-.2,-.15,-.3],jphi=[-800,-800,-700],E=[-150000]*3),[1,0,0])
        self.assertEqual(decision("thamnos_li24",eta=[-.5,-.4,-.5],E=[-170000,-170000,-180000]),[1,0,0])

    def test_helmi_sgr_latitude_not_galactic_b(self):
        self.assertEqual(decision("helmi_li24",jphi=[1000]*3,L_perp=[2000]*3,abs_B_sgr=[11,10,np.nan],b=[0,80,89]),[1,0,-1])
        self.assertAlmostEqual(float(sgr_latitude([5.6],[-14.2])[0]),1.52782297,places=6)
        # Independent spherical pole formula: not the Euler implementation.
        l=np.array([0,90,273.75,150]);b=np.array([0,60,-13.46,-30])
        expected=np.rad2deg(np.arcsin(np.sin(np.deg2rad(b))*np.sin(np.deg2rad(-13.46))+
             np.cos(np.deg2rad(b))*np.cos(np.deg2rad(-13.46))*np.cos(np.deg2rad(l-273.75))))
        np.testing.assert_allclose(sgr_latitude(l,b),expected,atol=2e-6)
        self.assertAlmostEqual(sgr_latitude([273.75],[-13.46])[0],90,places=5)

    def test_full_vector_and_limberg_inclination(self):
        pos=np.array([[-8,0,0],[1,2,3.]])
        vel=np.array([[0,200,10.],[4,5,6.]])
        native,canonical=angular_momenta(pos,vel)
        np.testing.assert_allclose(native,np.cross(pos,vel))
        self.assertEqual(native[0,2],-1600);self.assertEqual(canonical[0,2],1600)
        np.testing.assert_allclose(np.linalg.norm(native,axis=1),np.linalg.norm(canonical,axis=1))
        np.testing.assert_allclose(canonical,native*[1,-1,-1])
        f=adapt_features(computed_fixture())
        expected=np.degrees(np.arccos(f.Lz_native/np.sqrt(f.Lx_native**2+f.Ly_native**2+f.Lz_native**2)))
        np.testing.assert_allclose(f.inclination_limberg,expected)
        np.testing.assert_allclose(f.Ly_limberg,f.Ly_native)
        np.testing.assert_allclose(f.Jphi_limberg,f.Lz_limberg)
        self.assertTrue((f.inclination_limberg>90).all())
        np.testing.assert_allclose(f.action_ratio,(f.Jz-f.Jr)/(f.Jr+abs(f.Jphi_limberg)+f.Jz))

    def test_eta_uses_circular_angular_momentum(self):
        f=adapt_features(computed_fixture())
        np.testing.assert_allclose(f.eta,.8)
        self.assertFalse(np.allclose(f.eta,f.Lz/np.sqrt(f.Lx**2+f.Ly**2+f.Lz**2)))
        f.loc[0,"jphi"]=1
        with self.assertRaisesRegex(ValueError,"不一致"):adapt_features(f)

    def test_limberg_correct_ly_and_no_extra_cut(self):
        self.assertEqual(decision("wukong_limberg2024",jphi=[500]*6+[0,1000,-500],E=[-200000]*9,
            Ly_limberg=[-1999,-2000,0,-1999,-1999,-1999]+[0]*3,action_ratio=[.4,.4,.4,.3,.4,.4]+[.4]*3,
            inclination_limberg=[100,100,100,100,90,120]+[100]*3,FeH=[0]*9,ecc=[0]*9),[1,0,1,0,0,0,0,0,0])

    def test_wukong_uses_current_z_and_required_feh(self):
        self.assertEqual(decision("wukong_horta2023",jphi=[500]*3,E=[-150000]*3,ecc=[.5]*3,
            abs_z=[4,2,4],z_max=[10]*3,FeH=[-2,-2,np.nan]),[1,0,-1])

    def test_pontus_units_and_all_conditions(self):
        common=dict(E=[-164000]*3,jphi=[-100,-100000,5],Jr=[400]*3,Jz=[300]*3,L_perp=[600]*3,ecc=[.6]*3,r_peri=[2]*3,r_apo=[10]*3)
        self.assertEqual(decision("pontus_li24",**common),[1,0,0])

    def test_shakti_shiva_real_polygons(self):
        for cid in ("shakti_malhan_rix2024","shiva_malhan_rix2024"):
            vertices=BY_ID[cid].expression["vertices"];v=np.array(vertices)
            self.assertTrue(polygon_contains([v[:,0].mean()],[v[:,1].mean()],v)[0])
            self.assertTrue(polygon_contains(v[:,0],v[:,1],v).all())
            # A corner of the bounding rectangle lies outside the slanted edge.
            self.assertFalse(polygon_contains([v[:,0].min()+1],[v[:,1].max()-.0001],v)[0])
            self.assertFalse(polygon_contains([np.nan],[v[:,1].mean()],v)[0])
            _,_,lines=boundaries(BY_ID[cid],"jphi","E")
            self.assertEqual(len(lines[0][0]),5)

    def test_heracles_or_and_missing_logic(self):
        self.assertEqual(decision("heracles_horta2023",ecc=[.8]*6,E=[-230000]*6,FeH=[-1.6]*6,
            AlFe=[-.1,-.07,0,.1,np.nan,-.1],MgMn=[.25,.25,.6,.9,.6,.249]),[1,1,1,0,-1,0])
        # False dynamics is determinate despite an unresolved chemical OR.
        self.assertEqual(decision("heracles_horta2023",ecc=[.1],E=[-230000],FeH=[np.nan],AlFe=[np.nan],MgMn=[np.nan]),[0])

    def test_missing_inputs_count_as_misses_and_keep_denominator(self):
        f=pd.DataFrame(dict(sample_id=[0,1,2,3],E=[-130000,-130000,np.nan,-90000],jphi=[1,1,1,1],
                            action_valid=[False]*4))
        summary,flags,_=evaluate(f)
        row=summary.set_index("criterion_id").loc["gse_horta2023"]
        self.assertEqual((row.N_requested,row.N_hit,row.N_fail),(4,2,2))
        self.assertEqual(row.fraction,.5)
        self.assertEqual(row.reason_counts["missing_or_nonfinite:E"], 1)
        for cid in ("wukong_horta2023","heracles_horta2023"):
            row=summary.set_index("criterion_id").loc[cid]
            self.assertEqual((row.fraction,row.N_hit,row.N_fail),(0.,0,4))
            self.assertEqual(flags[cid].tolist(), ["false"] * 4)
            self.assertIn("globally_missing_chemistry", row.reason_counts)
        self.assertEqual(len(flags),4)

    def test_observation_identity_and_missing_rows(self):
        source=observation_fixture();obs,notes=observation_frame(source)
        self.assertEqual(source.sample_id.tolist(),obs.sample_id.tolist())
        np.testing.assert_array_equal(source[["ra","dec","distance","pmra","pmdec","rv"]],obs[["ra","dec","distance","pmra","pmdec","rv"]])
        self.assertEqual(observation_digest(obs),observation_digest(obs.copy()))
        full,_=observation_frame(source.drop(index=2),4)
        self.assertEqual(len(full),4);self.assertFalse(full.input_valid.iloc[2])
        self.assertTrue(np.isnan(full.distance.iloc[2]))
        source.loc[1,"sample_id"]=0
        with self.assertRaises(ValueError):observation_frame(source)
        source=observation_fixture();source["source_id"]=2.5466074039708415e18
        with self.assertRaisesRegex(ValueError,"字符串"):observation_frame(source)

    def test_profile_requires_full_physics_implementation(self):
        reference=reference_profile()
        config=dict(potential=copy.deepcopy(reference["potential"]),solar=dict(SOLAR),integration=dict(INTEGRATION))
        metadata=copy.deepcopy(reference["engine"])
        self.assertTrue(same_analysis_profile(config,metadata,reference)[0])
        config["solar"]["R0"]=8.21
        self.assertFalse(same_analysis_profile(config,metadata,reference)[0])
        config["solar"]=dict(SOLAR)
        config["integration"]["periods"]/=2
        self.assertEqual(same_analysis_profile(config,metadata,reference),(False,["integration.periods"]))
        config["integration"]=dict(INTEGRATION)
        config["potential"]["ini_text"]+="\n# parameter snapshot changed"
        self.assertFalse(same_analysis_profile(config,metadata,reference)[0])
        self.assertFalse(same_analysis_profile(dict(potential={"name":"McMillan2017"}),{},reference)[0])
        self.assertAlmostEqual(SOLAR["V"],SOLAR["Vpec"]+SOLAR["vlsr"])

    def test_cache_branch_chemistry_and_display_changes(self):
        p=reference_profile();o,_=observation_frame(observation_fixture());digest=observation_digest(o)
        first=feature_key(digest,p,dict(branch="gaia"));other=feature_key(digest,p,dict(branch="bj"))
        self.assertNotEqual(first,other)
        changed=[replace(c,label=c.label+" edited",modifications=("new note",),primary_references=("naidu2020",)) for c in CRITERIA]
        self.assertEqual(logic_hash(),logic_hash(changed))
        self.assertEqual(evaluation_key({"gaia":first},{}),evaluation_key({"gaia":first},{},changed))
        archived_key = fingerprint(dict(feature_keys={"gaia":first}, chemistry=chemistry_key({}),
                                        logic=logic_hash(), toomre_vlsr_kms=None))
        self.assertNotEqual(evaluation_key({"gaia":first},{}), archived_key)
        numeric=[replace(CRITERIA[0],expression=dict(op="gt",field="Jr",value=999))]+list(CRITERIA[1:])
        self.assertNotEqual(logic_hash(),logic_hash(numeric))
        self.assertNotEqual(evaluation_key({"gaia":first},{}),evaluation_key({"gaia":first},dict(measurements={"FeH":dict(value=-2,error=.1)})))
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            a=save_presentation(tmp);b=save_presentation(tmp,changed)
            self.assertNotEqual(a,b);self.assertTrue((a/"substructure_criteria_snapshot.json").is_file())

    def test_chemistry_correlations_and_derived_mgmn(self):
        ids=np.arange(20000)
        cfg=dict(seed=123,mgmn_mode="derived",measurements=dict(FeH=dict(value=-2,error=None),
            MgFe=dict(value=.5,error=.2),MnFe=dict(value=-.3,error=.3)),correlations={"MgFe,MnFe":.7})
        a,meta=chemical_samples(ids,cfg);b,_=chemical_samples(ids,cfg)
        pd.testing.assert_frame_equal(a,b);np.testing.assert_allclose(a.MgMn,a.MgFe-a.MnFe)
        self.assertAlmostEqual(a.MgMn.var(),.2**2+.3**2-2*.7*.2*.3,delta=.003)
        self.assertTrue((a.FeH==-2).all());self.assertTrue(any("not propagated" in s for s in meta["assumptions"]))
        cfg["correlations"]={"MgFe,MnFe":1.1}
        with self.assertRaises(ValueError):chemical_samples(ids,cfg)

    def test_joint_chemistry_posterior_by_sample_id(self):
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            path=Path(tmp)/"joint.parquet"
            pd.DataFrame(dict(sample_id=[2,0,1],FeH=[-3,-1,-2],AlFe=[.3,.1,.2],MgMn=[.6,.2,.4])).to_parquet(path,index=False)
            cfg=dict(posterior_file=str(path),posterior_paired=True)
            frame,meta=chemical_samples([0,1,2],cfg)
            self.assertEqual(frame.FeH.tolist(),[-1,-2,-3]);self.assertEqual(meta["model"],"joint_chemistry_observation_posterior")
            with self.assertRaises(ValueError):chemical_samples([0,1,3],cfg)

    def test_covariance_validation(self):
        cfg=dict(measurements={"FeH":dict(value=-2),"AlFe":dict(value=0)},covariance=dict(fields=["FeH","AlFe"],matrix=[[.01,.02],[.02,.01]]))
        with self.assertRaisesRegex(ValueError,"半正定"):chemical_samples([0,1],cfg)
        cfg["covariance"]["matrix"]=[[.01,.005],[.005,.01]]
        frame,meta=chemical_samples(range(10000),cfg)
        self.assertAlmostEqual(frame.FeH.std(),.1,delta=.005)

    def test_plot_pairs_ids_and_never_computes(self):
        features=pd.DataFrame(dict(sample_id=[0,1,2],jphi=[100,200,300],E=[-130000,-130000,np.nan]))
        flags=pd.DataFrame(dict(sample_id=[2,0,1],wukong_horta2023=["false","true","unresolved"]))
        with patch("sdw.science.compute_shared",side_effect=AssertionError("must not run")),patch("sdw.sampling.generate_samples",side_effect=AssertionError("must not draw")):
            fig=criterion_plot(features,flags,BY_ID["wukong_horta2023"],"jphi","E")
        traces = {trace.name: trace for trace in fig.data}
        self.assertEqual(set(traces), {"未命中", "满足完整判据"})
        self.assertEqual(traces["未命中"].customdata[:, 0].tolist(), ["1"])
        self.assertEqual(traces["满足完整判据"].customdata[:, 0].tolist(), ["0"])
        self.assertEqual(float(traces["满足完整判据"].y[0]),-1.3)
        self.assertEqual(fig.layout.meta["N_missing_projection"],1)

    def test_different_distance_branches_remain_separate(self):
        a=pd.DataFrame(dict(sample_id=[0,1],ecc=[.8,.9],x=-8.,y=0.,vx=0.,vy=20.))
        b=a.assign(ecc=[.2,.3])
        sa,_,_=evaluate(a,branch="gaia");sb,_,_=evaluate(b,branch="bj")
        self.assertEqual(sa[sa.criterion_id=="gse_eccentricity"].fraction.iloc[0],1)
        self.assertEqual(sb[sb.criterion_id=="gse_eccentricity"].fraction.iloc[0],0)
        self.assertEqual(sa.distance_source.unique().tolist(),["gaia"])

    def test_original_and_prior_results_hashes_unchanged(self):
        self.assertTrue(verify_originals()["ok"])

    def test_real_saved_result_reload_and_same_inputs(self):
        record=RUNTIME/"substructure_real_request.json"
        if not record.exists():self.skipTest("real reference validation not yet executed")
        if not Path(read_json(record)["evaluation_path"]).exists():self.skipTest("historical reference result has been removed")
        result=load_evaluation(read_json(record)["evaluation_path"],load_samples=True)
        self.assertEqual(len(result["summary"]),13)
        branch=result["branches"]["gaia_zpc"]
        self.assertEqual(len(branch["features"]),10000)
        self.assertEqual(len(branch["flags"]),10000)
        ref=branch["features"]
        original=pd.read_parquet(APP/"runs/20261203T225709Z_823c7d5e6d/2546607403970841472_samples_gaia_zpc.parquet")
        np.testing.assert_array_equal(original[["ra","dec","distance","pmra","pmdec","rv"]],ref[["ra","dec","distance","pmra","pmdec","rv"]])
        # Replay the archived expressions and versions, including the former GSE rule.
        definitions = read_json(result["path"]/"substructure_criteria_snapshot.json")["criteria"]
        archived = {entry["criterion_id"]: Criterion.from_snapshot(entry) for entry in definitions}
        criteria=[archived[cid] for cid in result["summary"].criterion_id]
        a,flags,_=evaluate(ref,branch["chemistry"],criteria=criteria,branch="gaia_zpc")
        archived_summary = result["summary"]
        for key in ("N_requested", "N_hit"):
            np.testing.assert_array_equal(a[key], archived_summary[key])
        np.testing.assert_allclose(a.fraction, archived_summary.N_hit / archived_summary.N_requested)
        np.testing.assert_array_equal(a.N_fail, archived_summary.N_requested - archived_summary.N_hit)
        pd.testing.assert_series_equal(flags.sample_id, branch["flags"].sample_id)
        pd.testing.assert_frame_equal(flags.drop(columns="sample_id").eq("true"),
                                      branch["flags"].drop(columns="sample_id").eq("true"))


if __name__=="__main__":unittest.main()
