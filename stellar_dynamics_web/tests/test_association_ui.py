"""UI tests isolate display reruns from catalogue and MC operations."""
import sys
import types
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import streamlit.file_util as file_util
from streamlit.testing.v1 import AppTest
from sdw.paths import RUNTIME
from sdw.associations import ui
import sdw.associations as association_package

file_util.get_streamlit_file_path = lambda *parts: str(RUNTIME.joinpath("streamlit", *parts))


def fake_service():
    from sdw.associations.service import membership_query_signature
    module = types.ModuleType("sdw.associations.service")
    module.membership_query_signature = membership_query_signature
    module.catalogue_status = Mock(return_value={
        "version": "test-v1", "coverage": [{"catalogue_id": "test_d", "kind": "dtg", "coverage": "complete"}],
    })
    module.query_memberships = Mock(return_value={
        "status": "matched", "notes": [], "metadata": {"method": "exact_ID"},
        "matches": pd.DataFrame([{
            "kind": "dtg", "catalogue_id": "test_d", "display_name": "DTG4",
            "original_group_id": "g32", "substructure": "GSE", "grouping_version": "main",
            "membership_role": "published_member", "identity_method": "exact_original_ID",
            "reference_url": "https://example.test/paper", "source_url": "https://example.test/table",
        }]),
    })
    module.result_fingerprint = Mock(side_effect=lambda result: result["test_fingerprint"])
    module.evaluate_result = Mock(return_value={
        "input_fingerprint": "input-v1",
        "metadata": {"input_fingerprint": "input-v1", "catalogue_version": "test-v1"},
        "summary": pd.DataFrame([{
            "kind": "dtg", "catalogue_id": "test_d", "display_name": "DTG4", "substructure": "GSE",
            "fields": "E,jphi", "n_reference": 12, "distance_source": "custom",
            "N_requested": 4, "N_hit": 3, "N_fail": 1, "N_unresolved": 0,
            "fraction": .75, "status": "complete", "reference_url": "https://example.test/paper",
        }]),
    })
    module.load_result_evaluation = Mock(return_value=None)
    return module


class LiteratureUITests(unittest.TestCase):
    def test_membership_explicit_trigger_target_change_and_stream_slot(self):
        service = fake_service()
        script = """
import streamlit as st
from sdw.associations.ui import render_associations
sid=st.session_state.setdefault('test_target','1234567890123456789')
render_associations(target={'source_id':sid,'release':'DR3'},mode='membership')
"""
        with patch.object(association_package, "service", service, create=True):
            at = AppTest.from_string(script, default_timeout=15).run()
            self.assertFalse(at.exception)
            service.query_memberships.assert_not_called()
            self.assertFalse(any(e.label == "已接入目录与覆盖范围" for e in at.expander))
            radius = at.number_input(key="literature_membership_members_radius")
            self.assertEqual(radius.label, "星流成员坐标匹配半径 [arcsec]")
            self.assertIn("Gaia ID 匹配独立于此半径", radius.proto.help)
            at.button(key="literature_membership_members_query").click().run()
            self.assertFalse(at.exception)
            service.query_memberships.assert_called_once()
            self.assertEqual(service.query_memberships.call_args.args[0]["source_id"], "1234567890123456789")
            self.assertTrue(any("DTG4" in str(table.value) for table in at.dataframe))
            self.assertTrue(any("星流成员结果显示于此" in item.value for item in at.info))
            at.run()
            service.query_memberships.assert_called_once()
            at.session_state["test_target"] = "1234567890123456788"
            at.run()
            self.assertFalse(at.exception)
            self.assertTrue(any("不对应当前目标" in item.value for item in at.warning))
            service.query_memberships.assert_called_once()

    def test_compatibility_rerenders_do_not_compute_and_stale_results_are_marked(self):
        service = fake_service()
        script = """
import streamlit as st
import pandas as pd
from sdw.associations.ui import render_associations
result=st.session_state.setdefault('test_result',{'persistent':False,'run_id':'fixture',
 'test_fingerprint':'input-v1','config':{'config_fingerprint':'config-v1'},
 'samples':{'custom':pd.DataFrame({'sample_id':[0,1,2,3]})}})
render_associations(result=result,current_fingerprint='config-v1',mode='compatibility')
"""
        with patch.object(association_package, "service", service, create=True):
            at = AppTest.from_string(script, default_timeout=15).run()
            self.assertFalse(at.exception)
            service.evaluate_result.assert_not_called()
            dtg = next(tab for tab in at.tabs if tab.label == "DTG 3σ 相容度")
            coverage = next(e for e in dtg.expander if e.label == "已接入目录与覆盖范围")
            self.assertTrue(any(c.value == "参考目录版本：test-v1" for c in coverage.caption))
            self.assertTrue(any("参考引力势、太阳参数和符号" in c.value for c in dtg.caption))
            self.assertFalse(any("查询成员表和计算相容度分别触发" in c.value for c in dtg.caption))
            self.assertTrue(any(b.key=="stream_track_compute" for b in at.button))
            at.button(key="literature_compatibility_compat_evaluate").click().run()
            self.assertFalse(at.exception)
            service.evaluate_result.assert_called_once()
            self.assertTrue(any("75.00%" in str(table.value) for table in at.dataframe))
            self.assertTrue(any("高相容度也不等于成员概率" in item.value for item in at.warning))
            at.checkbox(key="literature_compatibility_compat_dtgall").check().run()
            self.assertFalse(at.exception)
            service.evaluate_result.assert_called_once()
            service.query_memberships.assert_not_called()
            result = at.session_state["test_result"]
            result["test_fingerprint"] = "input-v2"
            at.session_state["test_result"] = result
            service.catalogue_status.return_value = {"version": "test-v2", "coverage": []}
            at.run()
            self.assertFalse(at.exception)
            self.assertTrue(any("不对应当前 MC" in item.value for item in at.warning))
            self.assertTrue(any("不同版本的参考目录" in item.value for item in at.warning))
            service.evaluate_result.assert_called_once()
            at.button(key="literature_compatibility_compat_load").click().run()
            service.load_result_evaluation.assert_called_once()
            service.evaluate_result.assert_called_once()

    def test_partial_fraction_is_not_presented_as_complete(self):
        shown = ui.compatibility_view(pd.DataFrame([{
            "display_name": "DTG1", "fraction": float("nan"), "status": "partial",
            "fraction_lower_bound": .2, "fraction_upper_bound": .4,
        }]))
        self.assertIn("未完整确定", shown.iloc[0]["3σ 相容度"])
        self.assertIn("20.00–40.00%", shown.iloc[0]["3σ 相容度"])

    def test_projection_pairs_ids_and_scales_energy_display_only(self):
        model = {"group_key": "test:g1", "fields": ["E", "jphi"],
                 "center": {"E": -100000., "jphi": 100.},
                 "scales": {"E": 1000., "jphi": 10.}, "units": {"jphi": "kpc km/s"}}
        features = pd.DataFrame({"sample_id": [0, 1, 2], "E": [-100000., -99000., float("nan")], "jphi": [100., 110., 120.]})
        flags = pd.DataFrame({"sample_id": [2, 0, 1], "test:g1": [-1, 1, 0]})
        figure = ui.box_projection(features, flags, model, "E", "jphi")
        self.assertEqual(figure.layout.meta["N_finite_projection"], 2)
        self.assertAlmostEqual(figure.layout.shapes[0].x0, -1.03)
        self.assertAlmostEqual(figure.layout.shapes[0].x1, -.97)
        self.assertEqual(figure.layout.shapes[0].y0, 70.)
        self.assertEqual(figure.layout.shapes[0].y1, 130.)
        inside = next(trace for trace in figure.data if trace.name == "满足完整3σ框")
        self.assertEqual(inside.x[0], -1.)
        self.assertEqual(inside.y[0], 100.)
        self.assertEqual(inside.customdata[0][0], "0")
        self.assertEqual(features.iloc[0].E, -100000.)


if __name__ == "__main__":
    unittest.main()
