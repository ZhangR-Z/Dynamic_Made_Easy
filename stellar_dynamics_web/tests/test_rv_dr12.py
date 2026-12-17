"""Synthetic protocol fixtures; live catalogue checks are recorded separately."""
import copy
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from astropy.time import Time
from sdw.catalogs import CatalogError
from sdw.lamost import lamost_rv
from sdw.rv import record, normalize_time, custom_rv, eligible_records, adopt_rv, time_example, TIME_FORMATS, TIME_SCALES
from sdw.plots import rv_series

SID="5853498713190525697"


class Client:
    def __init__(self):
        self.fail=set()
        self.calls=[]
        base=dict(uid="Gfixture",gaia_source_id=SID,ra=180.,dec=30.,mjd=60310,rv=10.,rv_err=1.,**{"class":"STAR"})
        self.data={"public.stellar":[dict(base,obsid="1001"),dict(base,obsid="1002",mjd=60311,rv=12.)],
                   "public.mec":[dict(uid="Gfixture",obsid_list="1001;1002",midmjm_list="86847840;86849280")],
                   "public.med_catalogue":[]}
        for minute,coadd,velocity in [(86847840,0,10.),(86847860,0,12.),(None,1,11.)]:
            for band in ["B","R"]:
                self.data["public.med_catalogue"].append(dict(base,obsid="2001",mobsid=f"2001{minute}{band}",
                    lmjm=minute,coadd=coadd,band=band,rv_br1=velocity,rv_br1_err=.5,
                    rv_br_flag=0,bad_b=0,bad_r=0,fibermask=0))
    def schema(self,table):
        if table in self.fail:raise CatalogError("fixture service failure")
        if table=="public.med_catalogue":
            return {k:{} for k in self.data[table][0]} if self.data[table] else {k:{} for k in ("obsid","mobsid","uid","gaia_source_id","lmjm","coadd","band","rv_br1","rv_br1_err","rv_br_flag","ra","dec")}
        if table=="public.stellar":return {k:{} for k in ("obsid","uid","gaia_source_id","rv","rv_err","mjd","ra","dec")}
        return {k:{} for k in ("uid","obsid_list","midmjm_list")}
    def query(self,query,**kw):
        self.calls.append(query)
        table=query.split(" FROM ")[1].split()[0]
        return dict(rows=copy.deepcopy(self.data[table]),table_query=query,status="ok")


class LamostTests(unittest.TestCase):
    def target(self,release="DR3"):
        return dict(source_id=SID,release=release,ra=180.,dec=30.,ref_epoch=2016.,pmra=1000.,pmdec=0.)
    def test_exact_dr3_and_linked_dr4_preserve_all_exposures(self):
        for release in ["DR3","DR4"]:
            c=Client()
            result=lamost_rv(self.target(release),SID,client=c)
            self.assertEqual(result["status"],"ok")
            self.assertEqual(len(result["records"]),5) # 2 LRS + 2 MRS exposures + 1 MRS coadd
            self.assertTrue(all("DR12 v2.0" in r["release"] and r["match_confirmed"] for r in result["records"]))
            self.assertTrue(all("gaia_source_id='"+SID+"'" in q for q in c.calls if "FROM public.mec" not in q))
            mrs=[r for r in result["records"] if r["release"].endswith(" MRS")]
            self.assertTrue(all(len(r["product_ids"])==2 and len(r["related_products"])==2 for r in mrs))
            self.assertEqual(len({r["observation_id"] for r in mrs}),3)
            self.assertEqual(len(eligible_records(result["records"])),4)
            with self.assertRaises(ValueError):
                adopt_rv(mrs,"selected",[r["record_id"] for r in mrs])
    def test_local_minutes_and_day_precision_are_distinct(self):
        r=lamost_rv(self.target(),client=Client())["records"]
        lrs=next(x for x in r if x["observation_id"]=="1001")
        self.assertAlmostEqual(lrs["time_mjd_utc"],86847840/1440-8/24)
        self.assertNotIn("time_bin_days",lrs)
        visit=next(x for x in r if x["record_type"]=="visit")
        self.assertAlmostEqual(visit["time_mjd_utc"],86847840/1440-8/24)
        coadd=next(x for x in r if x["observation_id"].endswith(":coadd"))
        self.assertEqual(coadd["time_bin_days"],1.)
        self.assertIn("不代表曝光时刻",coadd["time_precision"])
    def test_partial_catalogue_failure_and_no_match(self):
        c=Client();c.fail.add("public.med_catalogue")
        result=lamost_rv(self.target(),client=c)
        self.assertEqual(result["status"],"partial")
        self.assertEqual(len(result["records"]),2)
        self.assertEqual(result["catalogue_status"]["MRS"]["status"],"request_failed")
        c=Client();c.data["public.stellar"]=[];c.data["public.med_catalogue"]=[]
        self.assertEqual(lamost_rv(self.target(),client=c)["status"],"no_match")
    def test_mec_schema_failure_does_not_lose_velocities(self):
        c=Client();c.data["public.mec"][0]["midmjm_list"]="86847840"
        result=lamost_rv(self.target(),client=c)
        lrs=result["catalogue_status"]["LRS AFGK"]
        self.assertEqual(len(lrs["records"]),2)
        self.assertEqual(lrs["related_time_products"][-1]["status"],"schema_changed")
        self.assertTrue(all(r["time_bin_days"]==1. for r in lrs["records"]))
    def test_coordinate_candidates_require_confirmation(self):
        c=Client();result=lamost_rv(self.target("DR4"),client=c)
        self.assertTrue(all(not r["match_confirmed"] for r in result["records"]))
        self.assertTrue(any("CONTAINS" in q for q in c.calls))
        self.assertGreater(result["records"][0]["match"]["search_radius_arcsec"],2.)
        self.assertIn("separation_from_j2000_arcsec",result["records"][0]["match"])
    def test_invalid_errors_and_conflicting_band_products(self):
        c=Client();c.data["public.stellar"][0]["rv_err"]=-9999.
        c.data["public.med_catalogue"][1]["rv_br1"]=500.
        records=lamost_rv(self.target(),client=c)["records"]
        self.assertIsNone(records[0]["rv_error"])
        conflict=next(r for r in records if r.get("independence_eligible") is False)
        self.assertFalse(conflict["quality_ok"])
        self.assertNotIn(conflict["record_id"],[r["record_id"] for r in eligible_records(records)])
        self.assertEqual(len(conflict["related_products"]),2)
    def test_wrong_gaia_id_is_not_an_empty_success(self):
        c=Client();c.data["public.stellar"][0]["gaia_source_id"]="123"
        result=lamost_rv(self.target(),client=c)
        self.assertEqual(result["status"],"partial")
        self.assertEqual(result["catalogue_status"]["LRS AFGK"]["status"],"ambiguous")


class RVTimePlotTests(unittest.TestCase):
    def test_format_and_scale_examples_refer_to_same_instant(self):
        for fmt in TIME_FORMATS:
            for scale in TIME_SCALES:
                result=normalize_time(time_example(fmt,scale),fmt,scale)
                self.assertAlmostEqual(result["time_mjd_utc"],60310.,places=7)
        self.assertEqual(time_example("isot","tai"),"2024-01-01T00:00:37.000")
        self.assertEqual(time_example("isot","tt"),"2024-01-01T00:01:09.184")
    def test_plot_pairs_times_errors_and_excludes_no_time(self):
        a=custom_rv(20,2,60311)
        b=custom_rv(10,1,60310)
        no_time=custom_rv(100,3)
        gaia=record("Gaia","DR4","1","epoch",30,4,time_info=normalize_time(2460310.5,"jd","tcb","barycentric"))
        day=custom_rv(5,1,"2024-01-01","iso")
        fig=rv_series([a,b,no_time,gaia,day])
        trace=fig.data[0]
        self.assertEqual(list(trace.y),[10,5,20])
        self.assertEqual(list(trace.error_y.array),[1,1,2])
        self.assertEqual(trace.x[0],"2024-01-01T00:00:00.000")
        self.assertEqual(trace.error_x.array[1],86400000.)
        numeric=rv_series([a,b],display="mjd")
        self.assertEqual(list(numeric.data[0].x),[60310.,60311.])
        separate=rv_series([gaia],"BJD TCB")
        self.assertEqual(list(separate.data[0].x),[2460310.5])


if __name__=="__main__":unittest.main()
