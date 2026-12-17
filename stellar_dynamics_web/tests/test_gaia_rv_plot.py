"""Synthetic regression records: Gaia epochs must not hide behind the UTC group."""
from copy import deepcopy
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
from sdw.plots import rv_series,rv_time_groups
from sdw.rv import record,normalize_time
from sdw.ui_helpers import cached_rv_figure


def rows():
    utc=[record("LAMOST","fixture","1",str(i),v,1.,time_info=normalize_time(60310+i))
         for i,v in enumerate([10.,11.])]
    gaia=[record("Gaia","DR4","1",str(i),v,e,quality_ok=i!=1,
                 time_info=normalize_time(t,"jd","tcb","barycentric"))
          for i,(t,v,e) in enumerate([(2460312.5,30.,3.),(2460310.5,20.,2.),(2460311.5,25.,None)])]
    duplicate=deepcopy(gaia[0]);duplicate["duplicate_of"]=gaia[0]["record_id"]
    no_time=record("Gaia","DR4","1","main",22.,1.,kind="combined")
    no_rv=record("Gaia","DR4","1","empty",None,None,time_info=normalize_time(2460313.5,"jd","tcb","barycentric"))
    return utc+gaia+[duplicate,no_time,no_rv]


class GaiaRVPlotTests(unittest.TestCase):
    def test_all_groups_display_gaia_and_utc_without_changing_times(self):
        records=rows();before=deepcopy(records)
        fig=rv_series(records,"all","calendar")
        self.assertEqual(rv_time_groups(records),["MJD UTC","BJD TCB"])
        self.assertEqual(fig.layout.meta["plotted_by_group"],{"MJD UTC":2,"BJD TCB":3})
        by_survey={trace.name:trace for trace in fig.data}
        gaia=by_survey["Gaia"];ground=by_survey["LAMOST"]
        self.assertEqual(list(gaia.x),[2460310.5,2460311.5,2460312.5])
        self.assertEqual(list(gaia.y),[20.,25.,30.])
        self.assertEqual(gaia.error_y.array[0],2.)
        self.assertTrue(np.isnan(gaia.error_y.array[1]))
        self.assertEqual(gaia.error_y.array[2],3.)
        self.assertEqual(ground.x[0],"2024-01-01T00:00:00.000")
        self.assertNotEqual(gaia.xaxis,ground.xaxis)
        self.assertEqual(fig.layout.xaxis.type,"date")
        self.assertEqual(fig.layout.xaxis2.type,"linear")
        self.assertIsNone(fig.layout.xaxis.matches)
        self.assertIsNone(fig.layout.xaxis2.matches)
        self.assertIn("BJD TCB",fig.layout.xaxis2.title.text)
        self.assertEqual(records,before)

    def test_quality_failures_stay_visible_and_are_marked(self):
        gaia=next(t for t in rv_series(rows(),"all").data if t.name=="Gaia")
        self.assertEqual(gaia.marker.symbol[0],"x-open")
        self.assertEqual(gaia.customdata[0][9],"未通过")
        self.assertEqual(len(gaia.y),3)

    def test_single_gaia_group_keeps_its_bjd_axis(self):
        records=[r for r in rows() if r["survey"]=="Gaia"]
        fig=rv_series(records,"all","calendar")
        self.assertEqual(len(fig.data),1)
        self.assertNotIn("xaxis2",fig.layout)
        self.assertEqual(fig.layout.xaxis.type,"linear")
        self.assertEqual(fig.layout.xaxis.title.text,"观测时间 [BJD TCB]")
        self.assertEqual(len(fig.data[0].x),3)

    def test_duplicate_only_groups_do_not_create_empty_panels(self):
        duplicate=record("other","fixture","1","dup",10.,1.,time_info=normalize_time(2460310.5,"jd","tdb","barycentric"))
        duplicate["duplicate_of"]="elsewhere"
        self.assertNotIn("BJD TDB",rv_time_groups(rows()+[duplicate]))

    def test_quality_changes_invalidate_single_cached_figure(self):
        records=rows();state={}
        first=cached_rv_figure(state,records,"all","calendar")
        records[2]["quality_ok"]=False
        second=cached_rv_figure(state,records,"all","calendar")
        self.assertIsNot(first,second)
        self.assertIs(second,cached_rv_figure(state,records,"all","calendar"))
        self.assertEqual(list(state),["_rv_chart_cache"])


if __name__=="__main__":unittest.main()
