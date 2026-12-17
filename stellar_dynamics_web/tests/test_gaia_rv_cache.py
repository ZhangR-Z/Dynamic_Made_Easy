"""Synthetic transport responses for exact-ID DR4 epoch caching and failures."""
import os
from pathlib import Path
import sys
import tempfile
import time
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import requests
from sdw.paths import RUNTIME
from sdw.common import fingerprint
from sdw.rv import gaia_epochs,query_surveys

SID="5853498713190525697"


def payload(rv=10.,sid=SID):
    return ("source_id,transit_id,rv_validity_flag,rv_invalid_reason,obs_time_rv,radial_velocity,radial_velocity_error\n"
            f"{sid},1234567890123456789,true,0,1800.,{rv},2.\n").encode()


def response(raw=b"",status=200):
    return SimpleNamespace(status_code=status,content=raw,url="synthetic-test-transport",raise_for_status=lambda:None)


class GaiaRVCacheTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(dir=RUNTIME)
        self.addCleanup(self.tmp.cleanup)
        self.directory=Path(self.tmp.name)
        (self.directory/"cache").mkdir()
        self.patch=patch("sdw.rv.RUNTIME",self.directory)
        self.patch.start();self.addCleanup(self.patch.stop)
        params=dict(RETRIEVAL_TYPE="EPOCH_PARAMETERS_RVS_SINGLE",ID=SID,RELEASE="Gaia DR4",FORMAT="VOTABLE",
                    DATA_STRUCTURE="DATAMODEL_GAIA",LINKING_PARAMETER="SOURCE_ID")
        self.file=self.directory/"cache"/(fingerprint(params)+".datalink")
        self.target=dict(source_id=SID,release="DR4",table="synthetic",radial_velocity=11.,radial_velocity_error=1.)

    def test_valid_cached_epochs_are_reused_with_provenance(self):
        self.file.write_bytes(payload())
        with patch("sdw.rv.requests.get",return_value=response(status=204)) as fetch:
            result=gaia_epochs(self.target)
        self.assertEqual(fetch.call_count,1)
        self.assertEqual(fetch.call_args.kwargs["params"]["RETRIEVAL_TYPE"],"EPOCH_PARAMETERS_RVS_DOUBLE")
        self.assertEqual(result["status"],"ok")
        self.assertEqual(result["records"][0]["object_id"],SID)
        self.assertEqual(result["records"][0]["observation_id"],"1234567890123456789")
        self.assertTrue(result["products"][0]["cache_used"])
        self.assertEqual(result["products"][0]["query_time_origin"],"缓存文件修改时间")

    def test_expired_cache_fetches_and_atomically_replaces_valid_response(self):
        self.file.write_bytes(payload())
        old=time.time()-86500;os.utime(self.file,(old,old))
        with patch("sdw.rv.requests.get",side_effect=[response(payload(20.)),response(status=204)]):
            result=gaia_epochs(self.target)
        self.assertEqual(result["records"][0]["rv"],20.)
        self.assertFalse(result["products"][0]["cache_used"])
        self.assertEqual(self.file.read_bytes(),payload(20.))
        self.assertEqual(list(self.file.parent.glob("*.tmp")),[])

    def test_forced_failed_refresh_does_not_destroy_successful_cached_measurements(self):
        original=payload();self.file.write_bytes(original)
        with patch("sdw.rv.requests.get",side_effect=[response(b"<html>temporary outage</html>"),response(status=204)]):
            result=gaia_epochs(self.target,refresh=True)
        self.assertEqual(result["status"],"request_failed")
        self.assertEqual(result["records"],[])
        self.assertEqual(self.file.read_bytes(),original)
        with patch("sdw.rv.requests.get",return_value=response(status=204)):
            self.assertEqual(gaia_epochs(self.target)["records"][0]["rv"],10.)

    def test_wrong_source_id_is_rejected_without_overwriting_cache(self):
        original=payload();self.file.write_bytes(original)
        with patch("sdw.rv.requests.get",side_effect=[response(payload(sid="123")),response(status=204)]):
            result=gaia_epochs(self.target,refresh=True)
        self.assertEqual(result["product_status"][0]["status"],"ambiguous")
        self.assertEqual(result["records"],[])
        self.assertEqual(self.file.read_bytes(),original)

    def test_partial_product_failure_retains_cached_epochs_and_reports_epoch_status(self):
        self.file.write_bytes(payload())
        with patch("sdw.rv.requests.get",side_effect=requests.Timeout("synthetic double product failure")):
            result=query_surveys(["Gaia"],self.target)["Gaia"]
        self.assertEqual(result["status"],"ok")
        self.assertEqual(result["epoch_status"],"partial")
        self.assertEqual(len(result["records"]),2)
        self.assertEqual(result["product_status"][1]["status"],"request_failed")


if __name__=="__main__":unittest.main()
