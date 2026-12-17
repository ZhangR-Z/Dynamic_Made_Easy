import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from sdw.paths import PROJECT
from sdw.solar import R0_OPTIONS,Z0_OPTIONS,VLSR_OPTIONS,MOTION_OPTIONS,solar_spec
import ast
import unittest
import numpy as np


class SolarTests(unittest.TestCase):
    def test_defaults_use_mcmillan_posterior_means(self):
        s=solar_spec()
        np.testing.assert_allclose(s["position_xyz_kpc"],[-8.20,0,.0208],rtol=0,atol=1e-12)
        np.testing.assert_allclose(s["velocity_xyz_kms"],[11.1,245.04,7.25],rtol=0,atol=1e-12)
        self.assertEqual(s["vlsr"],232.8)
        self.assertEqual(s["peculiar_velocity_kms"],[11.1,12.24,7.25])
        self.assertFalse(s["uncertainties_sampled"])
    def test_all_original_motion_options_preserve_signs_and_values(self):
        source=(PROJECT/"codeparts/cal_uvw.py").read_text()
        tree=ast.parse(source)
        node=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=="cal_uvw")
        ns={"np":np}
        exec(compile(ast.Module(body=[node],type_ignores=[]),"<original cal_uvw readonly>","exec"),ns)
        for key in ["law","hogg","schoenrich","dehnen","bovy","fei"]:
            for vlsr in [220.,233.1,240.]:
                with self.subTest(key=key,vlsr=vlsr):
                    s=solar_spec(motion_key=key,vlsr_key="custom",vlsr_custom=vlsr)
                    original=ns["cal_uvw"](model="pmradec",ra=0.,dec=0.,pmra=0.,pmdec=0.,vrad=0.,distance=1.,
                                           solarmotion=key,vlsr=vlsr)
                    np.testing.assert_allclose(s["velocity_xyz_kms"],original,rtol=0,atol=1e-12)
    def test_bovy_total_velocity_does_not_add_lsr_or_scale_with_r0(self):
        s=solar_spec(r0_key="custom",r0_custom=9.,motion_key="bovy",vlsr_key="custom",vlsr_custom=999.)
        self.assertEqual(s["V"],241.92)
        self.assertIsNone(s["vlsr"])
        self.assertIsNone(s["Vpec"])
        self.assertEqual(s["velocity_mode"],"total")
    def test_custom_values_and_validation(self):
        s=solar_spec("custom","custom","custom_peculiar","custom",r0_custom=8.3,z0_custom=.025,
                     uvw_custom=[10.,15.,8.],vlsr_custom=220.)
        self.assertEqual(s["position_xyz_kpc"],[-8.3,0.,.025])
        self.assertEqual(s["velocity_xyz_kms"],[10.,235.,8.])
        s=solar_spec(motion_key="custom_total",uvw_custom=[12.,250.,9.])
        self.assertEqual(s["V"],250.)
        self.assertIsNone(s["vlsr"])
        for kwargs in [dict(r0_key="custom",r0_custom=0.),dict(z0_key="custom",z0_custom=float("nan")),
                       dict(vlsr_key="custom",vlsr_custom=-1.),dict(motion_key="custom_peculiar",uvw_custom=[1.,2.])]:
            with self.assertRaises(ValueError):
                solar_spec(**kwargs)
    def test_reference_values_are_distinct_and_documented(self):
        self.assertEqual(R0_OPTIONS["mcmillan_best"]["value"],8.21)
        self.assertEqual(R0_OPTIONS["mcmillan_mean"]["value"],8.20)
        self.assertEqual(VLSR_OPTIONS["mcmillan_best"]["value"],233.1)
        self.assertEqual(VLSR_OPTIONS["mcmillan_mean"]["value"],232.8)
        for options in [R0_OPTIONS,Z0_OPTIONS,VLSR_OPTIONS,MOTION_OPTIONS]:
            for key,entry in options.items():
                if key.startswith("custom"):
                    continue
                self.assertTrue(entry["source"])
                self.assertTrue(entry["reference"])


if __name__=="__main__":
    unittest.main(verbosity=2)
