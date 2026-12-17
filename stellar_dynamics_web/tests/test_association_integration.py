"""Real reference data and saved-MC integration, without querying or resampling.

Historical runs are loaded read-only and explicitly converted to RAM-only
results before running the new comparison. No fixture is rewritten.
"""
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import streamlit.file_util as file_util
from streamlit.testing.v1 import AppTest
from sdw.paths import APP, RUNTIME
from sdw.associations import service
from sdw.associations.catalogue import load_catalogue

file_util.get_streamlit_file_path = lambda *parts: str(RUNTIME.joinpath("streamlit", *parts))


def snapshot(path):
    return {str(p.relative_to(path)): (p.stat().st_size, p.stat().st_mtime_ns)
            for p in path.rglob("*") if p.is_file()}


class LiteratureIntegrationTests(unittest.TestCase):
    def test_published_labels_distinguish_catalogue_and_grouping(self):
        groups = load_catalogue()["groups"].set_index("group_key")
        labels = groups["substructure"]
        self.assertEqual(labels["Dodd2023:original_clusters:5"], "Hot Thick Disk")
        self.assertEqual(labels["Dodd2023:original_hierarchy:5"], "Sequoia")
        self.assertEqual(labels["Lovdal2022:original_single_linkage:37"], "Thamnos 1")
        self.assertEqual(labels["Zepeda2023:main:4"], "GSE")
        self.assertEqual(labels["Zepeda2023:yoon_beers_I:4-GI"], "")
        dodd = groups[groups.index.str.startswith("Dodd2023:original_clusters:")]
        self.assertEqual(len(dodd), 91)
        self.assertEqual(set(dodd.loc[dodd.status.eq("excluded_by_author"), "original_group_id"]), {"67", "86"})

        script = """
from sdw.associations.ui import render_associations
render_associations(target={'source_id':'337478360953742592','release':'DR3'},mode='membership')
"""
        with patch("sdw.catalogs.TapClient.query", side_effect=RuntimeError("cross-release test failure")):
            at = AppTest.from_string(script, default_timeout=30).run()
            at.button(key="literature_membership_members_query").click().run()
        self.assertFalse(at.exception)
        main = next(table.value for table in at.dataframe if "文献分组" in table.value)
        clusters = main.loc[main["文献分组"].eq("Cluster 37"), "substructure"]
        self.assertEqual(clusters.tolist(), ["Sequoia", "Sequoia"])
        parent = next(expander for expander in at.expander if expander.label == "上级组文献记录")
        upper = parent.dataframe[0].value
        self.assertTrue(upper["文献分组"].eq("Group 5").all())
        self.assertEqual(upper["substructure"].tolist(), ["Sequoia"] * 3)

    def test_real_zhang_membership_survives_cross_release_failure(self):
        script = """
from sdw.associations.ui import render_associations
render_associations(target={'source_id':'2740128975242655232','release':'DR3'},mode='membership')
"""
        with patch("sdw.catalogs.TapClient.query", side_effect=RuntimeError("cross-release test failure")) as network, \
             patch("sdw.associations.service.query_memberships", wraps=service.query_memberships) as query:
            at = AppTest.from_string(script, default_timeout=30).run()
            self.assertFalse(at.exception)
            query.assert_not_called()
            network.assert_not_called()
            at.button(key="literature_membership_members_query").click().run()
            self.assertFalse(at.exception)
            query.assert_called_once()
            network.assert_called_once()
            tables = [table.value for table in at.dataframe if "文献分组" in table.value]
            self.assertTrue(tables)
            table = tables[0]
            self.assertTrue(table["文献分组"].str.contains("DTG4").any())
            self.assertTrue(table["substructure"].eq("GSE").any())
            self.assertTrue(table["原文"].str.startswith("https://").any())
            self.assertTrue(table["身份匹配"].str.startswith("same_release_exact_ID").any())
            self.assertTrue(table["身份匹配"].str.contains("作者原始标识").any())
            self.assertTrue(any("部分跨版本目录未完成查询" in item.value for item in at.caption))
            self.assertTrue(any("未在当前收录文献中找到匹配记录" in item.value for item in at.info))
            self.assertTrue(at.get("download_button"))
            at.run()
            self.assertFalse(at.exception)
            query.assert_called_once()
            network.assert_called_once()

    def test_real_10000_mc_action_conversion_is_ram_only_and_not_repeated(self):
        run = APP / "runs/20261208T152128Z_5971035a39"
        if not (run / "config.json").exists():
            self.skipTest("historical 10,000-row run unavailable")
        before = snapshot(run)
        script = f"""
import streamlit as st
from sdw.storage import load_run
from sdw.associations.ui import render_associations
if 'real_test_result' not in st.session_state:
    result=load_run({str(run)!r})
    result['persistent']=False
    result['run_id']='real-dtg-ui-test'
    result.pop('literature_association',None)
    st.session_state['real_test_result']=result
result=st.session_state['real_test_result']
render_associations(result=result,current_fingerprint=result['config']['config_fingerprint'],mode='compatibility')
"""
        with patch("sdw.sampling.generate_samples", side_effect=AssertionError("must reuse saved MC")) as sample, \
             patch("sdw.science.compute_shared", side_effect=AssertionError("must not integrate orbits")) as orbit, \
             patch("sdw.catalogs.TapClient.query", side_effect=AssertionError("must not query catalogues")) as network, \
             patch("sdw.associations.service.evaluate_result", wraps=service.evaluate_result) as evaluate:
            at = AppTest.from_string(script, default_timeout=120).run()
            self.assertFalse(at.exception)
            evaluate.assert_not_called()
            at.button(key="literature_compatibility_compat_evaluate").click().run(timeout=120)
            self.assertFalse(at.exception)
            evaluate.assert_called_once()
            result = at.session_state["real_test_result"]
            evaluation = result.get("literature_association")
            self.assertIsNotNone(evaluation)
            summary = evaluation["summary"]
            self.assertFalse(summary.empty)
            self.assertTrue(summary.N_requested.eq(10000).all())
            self.assertTrue(summary.status.isin(["complete", "partial"]).any())
            # This real input contains failed/non-finite draws. Their original
            # identities remain in the requested denominator and are unresolved.
            self.assertTrue(summary.N_unresolved.gt(0).any())
            self.assertTrue(any(b.key=="stream_track_compute" for b in at.button))
            self.assertGreaterEqual(len(at.get("download_button")), 2)
            for branch in evaluation["metadata"]["branches"].values():
                for profile in branch["reference_profiles"].values():
                    self.assertTrue(profile["same_observations_verified"])
                    self.assertFalse(profile["resampled"])
                    self.assertFalse(profile["orbit_integration"])
            at.checkbox(key="literature_compatibility_compat_dtgall").check().run(timeout=30)
            self.assertFalse(at.exception)
            evaluate.assert_called_once()
            next(button for button in at.button if button.label == "绘制已有 MC 与3σ框").click().run(timeout=30)
            self.assertFalse(at.exception)
            self.assertTrue(at.get("plotly_chart"))
            projection = at.session_state["_literature_projection"]["figure"]
            self.assertEqual(len(projection.layout.shapes), 1)
            self.assertEqual(projection.layout.shapes[0].type, "rect")
            self.assertLessEqual(projection.layout.meta["N_displayed"], 5000)
            self.assertEqual(projection.layout.meta["N_requested"], 10000)
            evaluate.assert_called_once()
            sample.assert_not_called()
            orbit.assert_not_called()
            network.assert_not_called()
        self.assertEqual(before, snapshot(run))


if __name__ == "__main__":
    unittest.main()
