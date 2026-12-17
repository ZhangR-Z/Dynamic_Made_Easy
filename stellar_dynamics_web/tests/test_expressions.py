import json
from pathlib import Path
import struct
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from sdw.expressions import PlotExpression, COMMAND_TABLE
from sdw.plots import candidates, histogram, scatter, expression_data, export_plot, preset_scatter, SCATTER_PRESETS
from sdw.paths import RUNTIME
from sdw.plot_limits import apply_axis_ranges, axis_ranges


class ExpressionTests(unittest.TestCase):
    def frame(self):
        return pd.DataFrame(dict(sample_id=[30,10,40,20],E=[-200000.,-150000.,np.nan,-100000.],
                                 jphi=[1000.,2000.,1000.,500.],jr=[3.,4.,0.,1.],jz=[1.,4.,9.,0.],ec=[.2,.3,.4,.5],
                                 vx=[3.,5.,8.,0.],vy=[4.,12.,15.,0.],vz=[0.,0.,0.,0.],l=[0.,30.,90.,180.],distance=[1.234,2.345,3.456,4.567]))
    def evaluate(self,text,frame=None):
        frame=self.frame() if frame is None else frame
        return PlotExpression(text,frame.columns).evaluate(frame)
    def test_only_direct_energy_is_scaled_and_raw_data_unchanged(self):
        f=self.frame();before=f.copy(deep=True)
        np.testing.assert_allclose(self.evaluate('E'),[-2.,-1.5,np.nan,-1.],equal_nan=True)
        np.testing.assert_allclose(self.evaluate('E-30*jphi'),[-230000.,-210000.,np.nan,-115000.],equal_nan=True)
        spec=PlotExpression('E-30*jphi',f.columns)
        self.assertEqual(spec.divisor,1.)
        np.testing.assert_allclose(self.evaluate('E/1e5'),[-2.,-1.5,np.nan,-1.],equal_nan=True)
        np.testing.assert_allclose(self.evaluate('E+0'),[-200000.,-150000.,np.nan,-100000.],equal_nan=True)
        self.assertEqual(PlotExpression('E',f.columns).notes,[])
        pd.testing.assert_frame_equal(f,before)
    def test_normalized_action_expressions_and_alphabetical_candidates(self):
        np.testing.assert_allclose(self.evaluate('jphi/(jr+jz+abs(jphi))'),[1000/1004,2000/2008,1000/1009,500/501])
        np.testing.assert_allclose(self.evaluate('(jz-jr)/(jr+jz+abs(jphi))'),[-2/1004,0.,9/1009,-1/501])
        frame=pd.DataFrame({name:[1.] for name in ['vR','ra','R','E','vPhi','distance','dec','jr','source_id','sample_id']})
        self.assertEqual(candidates({'first':frame,'second':frame}),['dec','distance','E','jr','R','ra','vPhi','vR'])
    def test_square_roots_logs_aliases_and_fullwidth_parentheses(self):
        np.testing.assert_allclose(self.evaluate('sqrt（jz）'),[1.,2.,3.,0.])
        np.testing.assert_allclose(self.evaluate('log10(jz)'),[0.,np.log10(4),np.log10(9),np.nan],equal_nan=True)
        np.testing.assert_allclose(self.evaluate('log10(-E)'),[np.log10(2e5),np.log10(1.5e5),np.nan,5.],equal_nan=True)
        for prefix in ['np.','numpy.','math.','']:
            np.testing.assert_allclose(self.evaluate(prefix+'sqrt(J_z)'),[1.,2.,3.,0.])
        np.testing.assert_allclose(self.evaluate('sqrt(vx^2+vy**2)'),[5.,13.,17.,0.])
    def test_domains_and_missing_samples_never_turn_into_valid_zeros(self):
        np.testing.assert_allclose(self.evaluate('sqrt(jz-2)**0'),[np.nan,1.,1.,np.nan],equal_nan=True)
        np.testing.assert_allclose(self.evaluate('E**0'),[1.,1.,np.nan,1.],equal_nan=True)
        result=self.evaluate('1/jz')
        self.assertTrue(np.isnan(result[-1]))
        self.assertTrue(np.isnan(self.evaluate('log(-jz)')).all())
    def test_documented_functions_and_unit_transformations(self):
        f=self.frame()
        expected={'hypot(vx,vy)':[5.,13.,17.,0.],
                  'sin(radians(l))':[0.,.5,1.,0.],
                  'degrees(arctan2(vy,vx))':np.degrees(np.arctan2(f.vy,f.vx)),
                  'clip(jz,1,5)':[1.,4.,5.,1.],
                  'maximum(jz,2)':[2.,4.,9.,2.],
                  'round(distance,2)':[1.23,2.35,3.46,4.57],
                  'cbrt(jz)':[1.,4**(1/3),9**(1/3),0.]}
        for text,values in expected.items():np.testing.assert_allclose(self.evaluate(text),values,atol=1e-14)
        for row in COMMAND_TABLE:
            PlotExpression(row['示例'],f.columns).evaluate(f)
        spec=PlotExpression('vx**2+vy**2',f.columns)
        self.assertEqual(spec.divisor,1.)
    def test_rejects_code_attributes_indexing_and_resource_abuse(self):
        invalid=["__import__('os').system('x')",'np.load(jz)','jz.__class__','np.__dict__',
                 'jz[0]','[x for x in jz]','jz if True else E','sqrt(jz,out=jz)',
                 'log10(jzz)','round(jz,jphi)','round(jz,99)','clip(jz,3,1)',
                 'sqrt(jz,2)','jz**100000','jz+1e999','2+2','jz > 0']
        for text in invalid:
            with self.subTest(text=text),self.assertRaises(ValueError):PlotExpression(text,self.frame().columns)
    def test_scatter_uses_joint_sample_mask_and_reports_invalid_counts(self):
        f=self.frame()
        graph=scatter({'branch':f},'E-30*jphi','log10(jz)')
        np.testing.assert_allclose(graph.data[0].x,[-230000.,-210000.])
        np.testing.assert_allclose(graph.data[0].y,[0.,np.log10(4)])
        self.assertEqual(np.asarray(graph.data[0].customdata).ravel().tolist(),[30,10])
        self.assertEqual(graph.layout.meta['branches']['branch']['excluded'],2)
        self.assertEqual(graph.layout.meta['branches']['branch']['x_valid'],3)
        shapes = graph.layout.shapes
        np.testing.assert_allclose([line.x0 for line in shapes[:3]], np.percentile(graph.data[0].x, [16, 50, 84]))
        np.testing.assert_allclose([line.y0 for line in shapes[3:]], np.percentile(graph.data[0].y, [16, 50, 84]))
        self.assertEqual([line.line.dash for line in shapes], ["dot", "solid", "dot"] * 2)
        with self.assertRaises(ValueError):scatter({'branch':f},'sqrt(-jz)','log10(jz)')
    def test_histogram_quantiles_and_separate_distance_branches(self):
        f=self.frame()
        second=f.copy();second.E=f.E+50000.
        fig=histogram({'first':f,'second':second},'E',10)
        self.assertEqual(sum(fig.data[0].y),3)
        self.assertEqual(sum(fig.data[1].y),3)
        self.assertAlmostEqual(fig.layout.shapes[1].x0,-1.5)
        self.assertAlmostEqual(fig.layout.shapes[4].x0,-1.)
        self.assertIn('10^5 (km/s)^2',fig.layout.xaxis.title.text)
    def test_exports_safe_names_units_and_replayable_expression_metadata(self):
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            f=self.frame()
            html,png=export_plot(tmp,{'branch':f},'scatter','E-30*jphi','sqrt(jz)')
            self.assertEqual(html.parent,Path(tmp)/'figures')
            self.assertGreater(png.stat().st_size,5000)
            text = html.read_text()
            self.assertIn('E-30*jphi',text)
            self.assertIn("X: P16=",text)
            self.assertIn("Y: P16=",text)
            meta=json.loads(html.with_name(html.stem+'_expressions.json').read_text())
            self.assertEqual(meta['x']['expression'],'E-30*jphi')
            self.assertEqual(meta['x']['display_divisor'],1.)
            self.assertEqual(meta['branches']['branch']['plotted'],3)
            self.assertEqual(meta['kind'],'scatter')
            self.assertIn('sample_id',text)
    def test_scatter_presets_use_saved_values_and_configured_toomre_center(self):
        frame = pd.DataFrame(dict(sample_id=[5,9,1],vx=[3.,5.,0.],vy=[230.,240.,250.],vz=[4.,12.,0.],
                                  jr=[10.,20.,0.],jz=[30.,10.,0.],jphi=[100.,-120.,0.]))
        samples = {"branch":frame}
        toomre = preset_scatter(samples,"Toomre Diagram",vlsr=236.)
        np.testing.assert_array_equal(toomre.data[0].x,frame.vy)
        np.testing.assert_array_equal(toomre.data[0].y,[5.,13.,0.])
        for guide,radius in zip(toomre.data[1:],(80,180)):
            self.assertEqual(guide.line.dash,"dash")
            np.testing.assert_allclose((np.asarray(guide.x)-236.)**2+np.asarray(guide.y)**2,radius**2)
            self.assertGreaterEqual(min(guide.y),0)
        self.assertEqual(len(toomre.data),3)
        self.assertEqual(len(preset_scatter(samples,"Toomre Diagram").data),1)
        diamond = preset_scatter(samples,"Action Diamond")
        np.testing.assert_allclose(diamond.data[0].x,[100/140,-120/150])
        np.testing.assert_allclose(diamond.data[0].y,[20/140,-10/150])
        self.assertEqual(diamond.layout.meta["branches"]["branch"]["excluded"],1)
        self.assertEqual(diamond.layout.width,diamond.layout.height)
        self.assertEqual(diamond.layout.yaxis.scaleanchor,"x")
        self.assertFalse(diamond.layout.yaxis.showgrid)
        self.assertFalse(diamond.layout.yaxis.zeroline)
        shapes = diamond.layout.shapes
        self.assertEqual([line.yref for line in shapes], ["y domain"] * 3 + ["y"] * 3)
        np.testing.assert_allclose([line.y0 for line in shapes[3:]], np.percentile(diamond.data[0].y, [16, 50, 84]))
        self.assertEqual([line.line.dash for line in shapes[3:]], ["dot", "solid", "dot"])
        self.assertEqual(list(diamond.data[1].x),[-1,0,1,0,-1])
        self.assertEqual(list(diamond.data[1].y),[0,1,0,-1,0])
        self.assertEqual(axis_ranges(diamond),{"x":[-1,1],"y":[-1,1]})
        apply_axis_ranges(diamond,-.5,.5,-.4,.4)
        self.assertEqual(axis_ranges(diamond),{"x":[-.5,.5],"y":[-.4,.4]})
        apply_axis_ranges(diamond)
        self.assertEqual(axis_ranges(diamond),{"x":[-1,1],"y":[-1,1]})
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            html,png=export_plot(tmp,samples,"scatter",*SCATTER_PRESETS["Toomre Diagram"],fig=toomre)
            meta = json.loads(html.with_name(html.stem+"_expressions.json").read_text())
            self.assertEqual(meta["toomre_vlsr_kms"],236.)
            self.assertEqual(meta["toomre_radii_kms"],[80,180])
            self.assertGreater(png.stat().st_size,5000)
            html,png=export_plot(tmp,samples,"scatter",*SCATTER_PRESETS["Action Diamond"],fig=diamond)
            width,height=struct.unpack(">II",png.read_bytes()[16:24])
            self.assertEqual(width,height)
            meta=json.loads(html.with_name(html.stem+"_expressions.json").read_text())
            self.assertEqual(meta["axis_ranges"],{"x":[-1,1],"y":[-1,1]})
    def test_only_actual_common_fields_and_unique_sample_ids(self):
        f=self.frame();other=f.drop(columns='jz')
        with self.assertRaises(ValueError):scatter({'one':f,'two':other},'E','sqrt(jz)')
        f.loc[1,'sample_id']=f.loc[0,'sample_id']
        with self.assertRaises(ValueError):scatter({'one':f},'E','jphi')


if __name__=='__main__':unittest.main()
