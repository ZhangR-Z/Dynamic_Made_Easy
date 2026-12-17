"""Display limits preserve MC data and the settings used in real exports."""
from copy import deepcopy
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from sdw.common import read_json
from sdw.paths import RUNTIME
from sdw.plots import histogram,scatter,export_plot
from sdw.plot_limits import apply_axis_ranges,axis_ranges,RANGE_INPUT_KEYS
from sdw.ui_helpers import clear_view_cache


def samples():
    return {"fixture":pd.DataFrame(dict(sample_id=[30,10,20],E=[-200000.,-150000.,-100000.],jz=[1.,4.,9.],jphi=[10.,20.,30.]))}


class PlotLimitTests(unittest.TestCase):
    def test_histogram_display_units_and_counts_stay_unchanged(self):
        frames=samples();fig=histogram(frames,"E",5)
        counts=np.array(fig.data[0].y,copy=True)
        centers=np.array(fig.data[0].x,copy=True)
        apply_axis_ranges(fig,"-1.8","-1.2","0","2")
        self.assertEqual(axis_ranges(fig),dict(x=[-1.8,-1.2],y=[0.,2.]))
        np.testing.assert_array_equal(fig.data[0].y,counts)
        np.testing.assert_array_equal(fig.data[0].x,centers)
        self.assertEqual(sum(fig.data[0].y),3)
        self.assertIn("10^5 (km/s)^2",fig.layout.xaxis.title.text)
        self.assertEqual(fig.layout.meta["branches"]["fixture"]["n_total"],3)

    def test_scatter_expression_ranges_do_not_filter_or_rescale_points(self):
        fig=scatter(samples(),"E-30*jphi","sqrt(jz)")
        x=np.array(fig.data[0].x,copy=True);y=np.array(fig.data[0].y,copy=True)
        ids=np.array(fig.data[0].customdata,copy=True)
        apply_axis_ranges(fig,"-2.1e5","-1.4e5","1.5","2.5")
        self.assertEqual(axis_ranges(fig)["x"],[-210000.,-140000.])
        np.testing.assert_array_equal(fig.data[0].x,x)
        np.testing.assert_array_equal(fig.data[0].y,y)
        np.testing.assert_array_equal(fig.data[0].customdata,ids)

    def test_invalid_limits_leave_both_axes_unchanged(self):
        fig=scatter(samples(),"E","jz")
        apply_axis_ranges(fig,-2.,-1.,0.,10.)
        for bad in [(0,1,3,2),(0,0,None,None),("not a number",1,0,1),(None,"NaN",None,None),(None,None,0,"inf")]:
            before=deepcopy(fig.to_plotly_json())
            with self.assertRaises(ValueError):apply_axis_ranges(fig,*bad)
            self.assertEqual(fig.layout.to_plotly_json(),before["layout"])

    def test_partial_bounds_auto_reset_and_repeat_apply_override_browser_zoom(self):
        fig=histogram(samples(),"E",5)
        apply_axis_ranges(fig,xmax=-1.2,ymin=0)
        self.assertEqual(fig.layout.xaxis.autorange,"min")
        self.assertEqual(fig.layout.yaxis.autorange,"max")
        self.assertEqual(axis_ranges(fig),dict(x=[None,-1.2],y=[0.,None]))
        revision=fig.layout.uirevision
        apply_axis_ranges(fig,xmax=-1.2,ymin=0)
        self.assertNotEqual(fig.layout.uirevision,revision)
        apply_axis_ranges(fig)
        self.assertEqual(axis_ranges(fig),dict(x=[None,None],y=[None,None]))
        self.assertTrue(fig.layout.xaxis.autorange)
        self.assertTrue(fig.layout.yaxis.autorange)

    def test_html_png_and_metadata_retain_manual_ranges(self):
        from matplotlib.figure import Figure
        frames=samples();fig=scatter(frames,"E","sqrt(jz)")
        apply_axis_ranges(fig,-1.8,-1.2,1.2,2.8)
        seen=[];savefig=Figure.savefig
        def capture(canvas,*args,**kwargs):
            seen.append((canvas.axes[0].get_xlim(),canvas.axes[0].get_ylim()))
            return savefig(canvas,*args,**kwargs)
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp,patch.object(Figure,"savefig",capture):
            html,png=export_plot(Path(tmp),frames,"scatter","E","sqrt(jz)",fig=fig)
            self.assertTrue(png.read_bytes().startswith(b"\x89PNG"))
            self.assertIn('"range":[-1.8,-1.2]',html.read_text())
            self.assertIn('"range":[1.2,2.8]',html.read_text())
            metadata=read_json(html.with_name(html.stem+"_expressions.json"))
            self.assertEqual(metadata["axis_ranges"],dict(x=[-1.8,-1.2],y=[1.2,2.8]))
            np.testing.assert_allclose(seen[-1],[[-1.8,-1.2],[1.2,2.8]])

    def test_clear_view_releases_range_drafts(self):
        state={key:"1e5" for key in RANGE_INPUT_KEYS}
        state["last_plot"]={"fig":"placeholder"}
        clear_view_cache(state)
        self.assertEqual(state,{})


if __name__=="__main__":unittest.main()
