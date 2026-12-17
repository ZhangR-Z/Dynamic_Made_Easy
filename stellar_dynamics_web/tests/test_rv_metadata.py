"""Published S/N semantics and physical, shared BJD(TDB) timestamps."""
import copy
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.time import Time
from astropy import units as u
from sdw.rv import record,normalize_time,desi_rv,adopt_rv
from sdw.rv_snr import spectral_snr
from sdw.rv_time import unified_time,SITES
from sdw.ui_helpers import prepared_rv_records,cached_rv_figure
from sdw.plots import rv_series

TARGET=dict(ra=180.,dec=30.,pmra=0.,pmdec=0.,ref_epoch=2016.)


class SpectralSNRTests(unittest.TestCase):
    def test_lamost_g_is_not_replaced_by_another_filter(self):
        r=record("LAMOST","DR12 LRS","1","1",10,1,raw={"snrg":12.,"snrr":90.,"snru":2.})
        self.assertEqual((r["snr"],r["snr_band"],r["snr_field"]),(12.,"g","snrg"))
        r["raw"]["snrg"]=None
        self.assertIsNone(spectral_snr(r)["snr"])
    def test_mrs_keeps_real_blue_red_snr_without_inventing_g(self):
        r=record("LAMOST","DR12 MRS","1","1",10,1,raw={"band":"R","snr":90.})
        r["related_products"]=[{"band":"R","snr":90.},{"band":"B","snr":30.}]
        info=spectral_snr(r)
        self.assertEqual((info["snr"],info["snr_band"]),(30.,"B"))
        self.assertEqual(len(info["snr_values"]),2)
        self.assertIn("未定义 g",info["snr_definition"])
    def test_desi_selects_rvs_sn_b_not_sqrt_angstrom_score(self):
        raw = {"sn_r": 20., "sn_b": 3., "sn_z": 50., "median_coadd_snr_b": 99.}
        r = record("DESI", "DR1 MWS", "1", "1", 10, 1, raw=raw)
        self.assertEqual((r["snr"], r["snr_band"], r["snr_field"]), (3., "B", "sn_b"))
        self.assertCountEqual(r["snr_values"], ["sn_b", "sn_r", "sn_z"])
        missing = spectral_snr(dict(r, raw=dict(raw, sn_b=None)))
        self.assertIsNone(missing["snr"])
    def test_gaia_measured_and_expected_values_are_distinguished(self):
        main=record("Gaia","DR4","1","main",10,1,raw={"rvs_spec_sig_to_noise":30.,"rv_expected_sig_to_noise":20.})
        epoch=record("Gaia","DR4","1","transit",10,1,raw={"expected_sig_to_noise":5.,"rvs_spec_sig_to_noise":30.})
        self.assertEqual(main["snr"],30.)
        self.assertEqual(len(main["snr_values"]),2)
        self.assertEqual(epoch["snr"],5.)
        self.assertIn("预期",epoch["snr_definition"])
        dr3=record("Gaia","DR3","1","main",10,1,raw={"rv_expected_sig_to_noise":20.})
        self.assertEqual(dr3["snr_field"],"rv_expected_sig_to_noise")
        no_epoch=record("Gaia","DR3","1","transit",10,1,raw={"rvs_spec_sig_to_noise":30.})
        self.assertIsNone(no_epoch["snr"])
    def test_galah_apogee_and_invalid_values(self):
        galah=record("GALAH","DR3","1","1",10,1,raw={"snrc3iraf":30.,"snrc2iraf":60.})
        self.assertEqual((galah["snr"],galah["snr_band"]),(30.,"CCD3"))
        apogee=record("APOGEE","DR17","1","1",10,1,raw={"snr":10.})
        self.assertEqual((apogee["snr"],apogee["snr_band"]),(10.,"H"))
        for value in [None,-9999.,np.nan,np.inf]:
            self.assertIsNone(record("LAMOST","DR12 LRS","1","1",10,.01,raw={"snrg":value})["snr"])


class CommonTimeTests(unittest.TestCase):
    def test_gaia_tcb_to_tdb_does_not_add_light_time_again(self):
        r=record("Gaia","DR4","1","1",10,1,time_info=normalize_time(2460310.5,"jd","tcb","barycentric"))
        before=copy.deepcopy(r)
        result=unified_time(r,TARGET)
        self.assertAlmostEqual(result["time_bjd_tdb"],Time(2460310.5,format="jd",scale="tcb").tdb.jd,places=9)
        self.assertEqual(result["time_light_travel_seconds"],0.)
        self.assertEqual(result["time_observatory"],"published barycentre")
        self.assertIn("not required",result["time_ephemeris"])
        self.assertIn("已统一",result["time_note"])
        self.assertEqual(result["time_native_note"],r["time_note"])
        self.assertNotEqual(result["time_bjd_tdb"],2460310.5)
        self.assertEqual(result["time_bjd_tdb"],unified_time(r,dict(TARGET,ra=0.))["time_bjd_tdb"])
        self.assertEqual(r,before)
    def test_ground_time_matches_independent_astropy_calculation(self):
        r=record("LAMOST","DR12 LRS","1","1",10,1,time_info=normalize_time(60310.))
        site=SITES["sites"]["BAO"]
        location=EarthLocation.from_geodetic(site["longitude"]*u.deg,site["latitude"]*u.deg,site["elevation"]*u.m)
        t=Time(60310.,format="mjd",scale="utc",location=location)
        direction=SkyCoord(180*u.deg,30*u.deg)
        expected=t.tdb+t.light_travel_time(direction,ephemeris="builtin")
        result=unified_time(r,TARGET)
        self.assertAlmostEqual(result["time_bjd_tdb"],expected.jd,places=9)
        self.assertGreater(abs(result["time_light_travel_seconds"]),10.)
        opposite=unified_time(r,dict(TARGET,ra=0.,dec=-30.))
        self.assertGreater(abs(opposite["time_bjd_tdb"]-result["time_bjd_tdb"])*86400,100.)
    def test_known_hjd_is_inverted_before_forward_barycentric_correction(self):
        location=EarthLocation.from_geocentric(0,0,0,u.m)
        t=Time(60310.,format="mjd",scale="utc",location=location)
        direction=SkyCoord(180*u.deg,30*u.deg)
        hjd=t.utc+t.light_travel_time(direction,"heliocentric",ephemeris="builtin")
        r=record("custom","fixture","1","1",10,1,time_info=normalize_time(hjd.jd,"jd","utc","heliocentric"))
        expected=t.tdb+t.light_travel_time(direction,ephemeris="builtin")
        self.assertAlmostEqual(unified_time(r,TARGET)["time_bjd_tdb"],expected.jd,places=8)
    def test_unknown_galah_time_and_no_time_rv_remain_usable(self):
        r=record("GALAH","DR3","1","1",10,1,time_info=normalize_time(60310.,"mjd","unknown"))
        result=unified_time(r,TARGET)
        self.assertEqual(result["time_conversion_status"],"scale_required")
        self.assertIsNone(result["time_bjd_tdb"])
        self.assertEqual(r["time_scale"],"unknown")
        self.assertEqual(adopt_rv([r],"single",[r["record_id"]])["value"],10.)
        no_time=record("custom","fixture","1","2",10,1)
        self.assertEqual(unified_time(no_time,TARGET)["time_conversion_status"],"no_time")
    def test_missing_site_is_explicit_geocentric_approximation(self):
        r=record("custom","fixture","1","1",10,1,time_info=normalize_time(60310.))
        result=unified_time(r,TARGET)
        self.assertEqual(result["time_conversion_status"],"ok")
        self.assertIn("21.3 ms",result["time_conversion_note"])
    def test_day_bins_and_coadd_ranges_are_transformed(self):
        r=record("LAMOST","DR12 LRS","1","1",10,1,time_info=normalize_time(60310.))
        r["time_bin_days"]=1.
        result=unified_time(r,TARGET)
        self.assertLess(abs(result["time_bjd_tdb_end"]-result["time_bjd_tdb"]-1.),.001)
        desi=record("DESI","DR1 MWS","1","1",10,1,time_info=normalize_time(60311.))
        desi["time_range_mjd_utc"]=[60310.,60312.]
        bounds=unified_time(desi,TARGET)
        self.assertLess(bounds["time_bjd_tdb_start"],bounds["time_bjd_tdb"])
        self.assertGreater(bounds["time_bjd_tdb_end"],bounds["time_bjd_tdb"])
    def test_exact_mec_time_replaces_stale_day_bin_in_old_records(self):
        r=record("LAMOST","DR12 LRS","1","1",10,1,time_info=normalize_time(60310.123))
        r.update(time_bin_days=1.,related_time_product="public.mec",time_format="midMJM（北京时间分钟）")
        result=unified_time(r,TARGET)
        self.assertEqual(result["time_bin_days"],0.)
        self.assertIsNone(result["time_bjd_tdb_end"])
        self.assertEqual(r["time_bin_days"],1.)
    def test_bad_record_does_not_stop_others_or_mutate_raw_time(self):
        good=record("LAMOST","DR12 LRS","1","1",10,1,time_info=normalize_time(60310.))
        bad=copy.deepcopy(good);bad.update(time_mjd_utc=None,time_raw="bad",time_format="iso")
        rows=prepared_rv_records({},[bad,good],TARGET)
        self.assertEqual(rows[0]["time_conversion_status"],"conversion_failed")
        self.assertEqual(rows[1]["time_conversion_status"],"ok")
    def test_cached_conversion_and_single_shared_axis_with_snr_hover(self):
        records=[record("Gaia","DR4","1","1",10,1,time_info=normalize_time(2460310.5,"jd","tcb","barycentric"),raw={"expected_sig_to_noise":5}),
                 record("LAMOST","DR12 LRS","1","1",20,2,time_info=normalize_time(60310.),raw={"snrg":30})]
        state={}
        prepared=prepared_rv_records(state,records,TARGET)
        with patch("sdw.rv_time.unified_time") as convert:
            again=prepared_rv_records(state,records,TARGET)
            self.assertEqual(again,prepared)
            numeric=cached_rv_figure(state,again,"unified","bjd")
            calendar=cached_rv_figure(state,again,"unified","calendar")
            convert.assert_not_called()
        self.assertEqual({trace.xaxis for trace in numeric.data},{None})
        self.assertEqual(numeric.layout.meta["plotted_by_group"],{"BJD TDB":2})
        self.assertEqual(numeric.layout.xaxis.type,"linear")
        self.assertEqual(calendar.layout.xaxis.type,"date")
        self.assertIn("S/N",numeric.data[0].hovertemplate)
        self.assertEqual(numeric.data[0].customdata[0][10],"5.0")
        with patch("sdw.rv_time.unified_time",wraps=unified_time) as convert:
            prepared_rv_records(state,records,dict(TARGET,ra=10.))
            self.assertEqual(convert.call_count,2)


class DESIMetadataTests(unittest.TestCase):
    def client(self,ambiguous=False,time_fail=False):
        class Client:
            def schema(self,table):
                if table.endswith("mws"):
                    result={k:{} for k in ["source_id","ref_id","targetid","vrad","vrad_err","sn_b","sn_r","rvs_warn","survey","program","healpix"]}
                    result["source_id"]["description"]="Gaia DR3 unique source identifier"
                    return result
                if time_fail:raise ValueError("synthetic time-service failure")
                return {k:{} for k in ["targetid","survey","program","healpix","mean_mjd","min_mjd","max_mjd"]}
            def query(self,query):
                if "FROM desi_dr1.mws" in query:
                    if "WHERE source_id=123" not in query or "SELECT *" in query or "sn_b" not in query:
                        raise AssertionError(query)
                    return {"rows":[dict(source_id="123",ref_id="456",targetid="999",vrad=10.,vrad_err=1.,sn_b=12.,sn_r=20.,
                                         rvs_warn=0,survey="main",program="bright",healpix="0")]}
                row=dict(targetid="999",survey="main",program="bright",healpix="0",mean_mjd=60311.,min_mjd=60310.,max_mjd=60312.)
                return {"rows":[row,dict(row)] if ambiguous else [row,dict(row,program="dark",mean_mjd=99999.)]}
        return Client()
    def test_desi_uses_dr3_id_and_exact_coadd_keys_for_time(self):
        with patch("sdw.rv.TapClient",return_value=self.client()):
            result=desi_rv(TARGET,linked_sid="123")
        r=result["records"][0]
        self.assertEqual((r["snr"],r["snr_band"]),(12.,"B"))
        self.assertEqual(r["time_mjd_utc"],60311.)
        self.assertEqual(r["time_range_mjd_utc"],[60310.,60312.])
        self.assertEqual(r["object_id"],"999")
    def test_ambiguous_or_failed_time_query_retains_rv_and_snr(self):
        for client in [self.client(ambiguous=True),self.client(time_fail=True)]:
            with patch("sdw.rv.TapClient",return_value=client):
                r=desi_rv(TARGET,linked_sid="123")["records"][0]
            self.assertEqual((r["rv"],r["snr"]),(10.,12.))
            self.assertIsNone(r["time_mjd_utc"])


if __name__=="__main__":unittest.main()
