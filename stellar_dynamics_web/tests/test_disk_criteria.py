"""Synthetic disk-population selections; never infer a real star's chemistry."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import copy
import tempfile
import unittest
from dataclasses import replace
from unittest.mock import patch
import numpy as np
import pandas as pd
from sdw.paths import APP,RUNTIME
from sdw.common import read_json,fingerprint,verify_originals
from sdw.substructure.registry import CRITERIA,BY_ID,STRUCTURES,logic_hash
from sdw.substructure.criteria import evaluate_expression
from sdw.substructure.evaluator import evaluate
from sdw.substructure.derived_features import with_derived_features,DERIVED_FIELDS,evaluation_vlsr
from sdw.substructure.cache import evaluation_key
from sdw.substructure.plotting import criterion_plot,boundaries
from sdw.substructure.reference_frame import sha256_file


MWTD="mwtd_project_beers2014"
VMPD="vmpd_zhang2024"
VLSR=232.8


class DiskCriteriaTests(unittest.TestCase):
    def test_expanded_registry_exactly_eleven_structures_fifteen_criteria(self):
        self.assertEqual(len(CRITERIA),15);self.assertEqual(len(STRUCTURES),11)
        self.assertEqual(BY_ID[VMPD].primary_references,("zhang2024",))
        self.assertEqual(BY_ID[VMPD].required_chemistry,("FeH",))

    def test_mwtd_four_conditions_strict_and_no_metallicity_floor(self):
        frame=pd.DataFrame(dict(jphi=[1,0,-1,1,1,1,1,1],ecc=[.3,.3,.3,.4,.3,.3,.3,.3],
            z_max=[2,2,2,2,3,2,2,np.nan],FeH=[-4,-2,-2,-2,-2,-.8,-.81,-2]))
        self.assertEqual(evaluate_expression(BY_ID[MWTD].expression,frame).tolist(),[1,0,0,0,0,0,1,-1])
        self.assertEqual(BY_ID[MWTD].primary_references,("beers2014",))

    def test_mwtd_missing_chemistry_counts_as_miss(self):
        frame=pd.DataFrame(dict(sample_id=[0,1,2],jphi=[10,-10,10],ecc=[.3,.3,.3],z_max=[2,2,2]))
        summary,flags,_=evaluate(frame,criteria=[BY_ID[MWTD]])
        row=summary.iloc[0]
        self.assertEqual(row.fraction,0.)
        self.assertEqual(flags[MWTD].tolist(),["false"]*3)
        self.assertEqual((row.N_hit,row.N_fail,row.N_requested),(0,3,3))
        self.assertEqual(row.reason_counts["globally_missing_chemistry"], ["FeH"])

    def test_metallicity_samples_pair_by_id(self):
        frame=pd.DataFrame(dict(sample_id=[0,1,2],jphi=[10]*3,ecc=[.3]*3,z_max=[2]*3))
        chem=pd.DataFrame(dict(sample_id=[2,0,1],FeH=[-1,-.8,-3]))
        summary,flags,_=evaluate(frame,chem,criteria=[BY_ID[MWTD]])
        self.assertEqual(flags[MWTD].astype(object).tolist(),["false","true","true"])
        self.assertAlmostEqual(summary.fraction.iloc[0],2/3)

    def test_disk_derived_fields_keep_native_velocity_sign(self):
        frame=pd.DataFrame(dict(sample_id=[0,1,2],x=[-8,8,0],y=[0,0,0],vx=[0,30,0],vy=[150,150,VLSR],vz=[20,40,0]))
        before=frame.copy(deep=True);out=with_derived_features(frame,vlsr=VLSR)
        pd.testing.assert_frame_equal(frame,before)
        self.assertEqual(out.vphi.iloc[0],-150)
        self.assertEqual(out.vphi.iloc[1],150)
        self.assertTrue(np.isnan(out.vphi.iloc[2]))
        np.testing.assert_array_equal(out.jphi.iloc[:2],[1200,-1200])
        np.testing.assert_allclose(out.v_lsr2_zhang2024,frame.vx**2+(frame.vy-VLSR)**2+frame.vz**2)
        np.testing.assert_allclose(out.v_lsr_zhang2024**2,out.v_lsr2_zhang2024)
        np.testing.assert_allclose(out.v_xz_zhang2024,np.hypot(frame.vx,frame.vz))
        self.assertEqual(DERIVED_FIELDS["v_lsr2_zhang2024"]["unit"],"(km/s)^2")

    def test_vmpd_strict_boundaries_include_metallicity(self):
        frame=pd.DataFrame(dict(ecc=[.4,.25,.6,.4,.4,.4,.4,.4],z_max=[2,2,2,3,2,2,2,2],
            vphi=[-150,-150,-150,-150,-200,-150,-150,-150],
            v_lsr_zhang2024=[100,100,100,100,100,180,100,100],FeH=[-2.1,-3,-3,-3,-3,-3,-2,-1.99]))
        self.assertEqual(evaluate_expression(BY_ID[VMPD].expression,frame).tolist(),[1,0,0,0,0,0,0,0])

    def test_vmpd_speed_norm_and_native_sign_from_saved_phase_space(self):
        # R direction chosen so v_phi=-vx; this isolates the Toomre speed cut.
        frame=pd.DataFrame(dict(sample_id=[0,1,2],x=[0]*3,y=[8]*3,vx=[179.,180.,181.],vy=[VLSR+10,VLSR,VLSR],vz=[0]*3,
            ecc=[.4]*3,z_max=[2]*3,FeH=[-2.3]*3))
        summary,flags,meta=evaluate(frame,criteria=[BY_ID[VMPD]],vlsr=VLSR)
        self.assertEqual(flags[VMPD].astype(object).tolist(),["true","false","false"])
        self.assertAlmostEqual(summary.fraction.iloc[0],1/3)
        # 179² greatly exceeds 180: the accepted point proves a speed-norm,
        # not a raw squared-sum threshold of 180, was used.
        self.assertGreater(179**2,180)
        self.assertEqual(evaluation_vlsr(meta),VLSR)
        _,shifted,_=evaluate(frame,criteria=[BY_ID[VMPD]],vlsr=220.)
        self.assertEqual(shifted[VMPD].tolist(),["false"]*3)
        missing,flags,_=evaluate(frame,criteria=[BY_ID[VMPD]])
        self.assertEqual(flags[VMPD].tolist(),["false"]*3)
        self.assertEqual(missing.fraction.iloc[0],0.)
        self.assertEqual(missing.reason_counts.iloc[0]["missing_vlsr"],3)

    def test_missing_chemistry_and_velocity_count_as_misses(self):
        frame=pd.DataFrame(dict(sample_id=[0,1],ecc=[.4,.8],z_max=[2,2],x=[-8,-8],y=[0,0],vx=[0,0],vy=[150,150],vz=[0,0]))
        summary,flags,_=evaluate(frame,criteria=[BY_ID[VMPD]],vlsr=VLSR)
        self.assertEqual(summary.fraction.iloc[0],0.)
        self.assertEqual(flags[VMPD].tolist(),["false","false"])
        frame["FeH"]=-3.;frame.loc[0,"vx"]=np.nan
        summary,flags,_=evaluate(frame,criteria=[BY_ID[VMPD]],vlsr=VLSR)
        self.assertEqual(summary.N_requested.iloc[0],2)
        self.assertEqual(summary.N_fail.iloc[0],2)
        self.assertEqual(summary.reason_counts.iloc[0]["missing_or_nonfinite:v_lsr_zhang2024"],1)

    def test_derived_formulas_participate_in_numerical_cache_key(self):
        criterion=BY_ID[VMPD]
        self.assertIn("derived_feature_definitions",criterion.logic())
        old=logic_hash([criterion])
        changed=replace(criterion,label="New display title",modifications=("new note",))
        self.assertEqual(logic_hash([changed]),old)
        with patch.dict(DERIVED_FIELDS["v_lsr_zhang2024"],formula="modified definition"):
            self.assertNotEqual(logic_hash([criterion]),old)
        self.assertNotEqual(evaluation_key({"branch":"features"},{},vlsr=220.),
                            evaluation_key({"branch":"features"},{},vlsr=VLSR))

    def test_disk_regions_can_overlap(self):
        frame=pd.DataFrame(dict(sample_id=[0],x=[-8],y=[0],vx=[0],vy=[150],vz=[20],
            jphi=[1200],ecc=[.3],z_max=[2],FeH=[-2.5]))
        summary,flags,_=evaluate(frame,criteria=[BY_ID[MWTD],BY_ID[VMPD]],vlsr=VLSR)
        self.assertEqual(flags[MWTD].astype(object).tolist(),["true"])
        self.assertEqual(flags[VMPD].astype(object).tolist(),["true"])

    def test_saved_derived_fields_reload_after_run_relocation(self):
        from sdw.common import write_json
        from sdw.substructure.cache import load_branch_features
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            run=Path(tmp);feature=run/"substructure/features/test/reference.parquet"
            feature.parent.mkdir(parents=True)
            original=pd.DataFrame(dict(sample_id=[0,1],x=[-8,-8],y=[0,0],vx=[0,20],vy=[150,160],vz=[10,20]))
            original.to_parquet(feature,index=False)
            result=run/"substructure/evaluations/test";result.mkdir(parents=True)
            extra=result/"substructure_derived_features_gaia.parquet"
            derived=with_derived_features(original,vlsr=236.)[["sample_id",*DERIVED_FIELDS]]
            derived.to_parquet(extra,index=False)
            metadata=dict(features_run_relative=str(feature.relative_to(run)),features_file="/unavailable/old/run/reference.parquet",
                          derived_features_sha256=sha256_file(extra))
            loaded=load_branch_features(result,"gaia",metadata)
            np.testing.assert_allclose(loaded.v_lsr_zhang2024,derived.v_lsr_zhang2024)
            self.assertEqual(loaded.sample_id.tolist(),[0,1])

    def test_vmpd_toomre_projection_has_correct_semicircle(self):
        _,_,lines=boundaries(BY_ID[VMPD],"vy","v_xz_zhang2024",vlsr=220.)
        self.assertEqual(len(lines),1);x,y,_=lines[0]
        np.testing.assert_allclose((x-220.)**2+y**2,180**2,rtol=1e-12)
        self.assertGreaterEqual(y.min(),0)
        self.assertIn("用户已确认"," ".join(BY_ID[VMPD].modifications))
        historical=dict(derived_feature_definitions={"v_lsr_zhang2024":dict(center_kms=233.1)})
        self.assertEqual(evaluation_vlsr(historical),233.1)
        self.assertIsNone(evaluation_vlsr(dict(historical,toomre_vlsr_kms=None)))

    def test_original_thresholds_transform_to_jphi_except_updated_gse_rule(self):
        before=read_json(APP/"tests/fixtures/disk_criteria_before.json")
        self.assertEqual(fingerprint(before["old_criteria"]), before["old_logic_hash"])

        def in_jphi(node):
            renamed = dict(node)
            if "args" in node:
                renamed["args"] = [in_jphi(child) for child in node["args"]]
            if node.get("field") == "abs_Lz":
                renamed["field"] = "abs_jphi"
            if node.get("field") == "Lz":
                renamed["field"] = "jphi"
            if node.get("field") == "Lz_limberg":
                renamed.update(field="jphi", lo=-node["hi"], hi=-node["lo"])
            if node.get("x") == "Lz":
                renamed["x"] = "jphi"
            return renamed

        for saved in before["old_criteria"]:
            key = saved["criterion_id"]
            if key != "gse_eccentricity":
                self.assertEqual(BY_ID[key].expression, in_jphi(saved["expression"]), key)

    def test_preserve_existing_reference_features_and_science(self):
        self.assertTrue(verify_originals()["ok"])

    def test_mwtd_plot_uses_saved_same_row_and_boundaries(self):
        frame=pd.DataFrame(dict(sample_id=[0,1],jphi=[10,20],ecc=[.2,.3],z_max=[2,4]))
        chemistry=pd.DataFrame(dict(sample_id=[1,0],FeH=[-2,-2]))
        summary,flags,_=evaluate(frame,chemistry,criteria=[BY_ID[MWTD]])
        with patch("sdw.science.compute_shared",side_effect=AssertionError("no integration")),patch("sdw.sampling.generate_samples",side_effect=AssertionError("no observation sampling")):
            fig=criterion_plot(frame,flags,BY_ID[MWTD],"ecc","z_max",chemistry)
        self.assertEqual(fig.layout.meta["N_requested"],2)
        vertical,horizontal,_=boundaries(BY_ID[MWTD],"ecc","z_max")
        self.assertEqual(vertical,[.4]);self.assertEqual(horizontal,[3])


if __name__=="__main__":unittest.main()
