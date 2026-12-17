import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import unittest
from unittest.mock import patch
import streamlit.file_util as file_util
from streamlit.testing.v1 import AppTest
from sdw.paths import APP,RUNTIME
from sdw.common import read_json,fingerprint

file_util.get_streamlit_file_path=lambda *parts:str(RUNTIME.joinpath("streamlit",*parts))


class SubstructureUITests(unittest.TestCase):
    def test_archived_summary_displays_a_single_hit_percentage(self):
        import pandas as pd
        from sdw.substructure.ui import summary_view

        archived = pd.DataFrame([
            dict(structure_id="mwtd", structure="MWTD", criterion_id="mwtd_project_beers2014",
                 selection_method="MWTD", reference="Beers2014", distance_source="gaia_zpc",
                 N_hit=0, N_requested=10000, N_unresolved=10000, fraction=None,
                 fraction_lower_bound=0., fraction_upper_bound=1., status="not_evaluated_missing_chemistry"),
            dict(structure_id="gse", structure="GSE", criterion_id="gse_horta2023",
                 selection_method="E–Jphi", reference="Horta2023", distance_source="gaia_zpc",
                 N_hit=2000, N_requested=10000, N_unresolved=300, fraction=.2,
                 fraction_lower_bound=.2, fraction_upper_bound=.23, status="partial"),
        ])
        view = summary_view(archived, sort=True)
        self.assertEqual(view.Compatibility.tolist(), ["20.00%", "0.00%"])
        self.assertEqual(view["MC Total"].tolist(), [10000, 10000])
        self.assertNotIn("Unresolved", view.columns)

    def test_high_eccentricity_history_keeps_the_evaluated_formula_and_citation(self):
        from dataclasses import replace
        import pandas as pd
        from sdw.substructure.cache import presentation_snapshot
        from sdw.substructure.evaluator import evaluate
        from sdw.substructure.registry import BY_ID, cut

        current = BY_ID["gse_eccentricity"]
        previous = replace(current, expression=cut("ecc", "gt", .7), formula="ecc > 0.7",
                           criterion_version="1.0.0", primary_references=("naidu2020",), plots=(("ecc",None),))
        samples = pd.DataFrame(dict(sample_id=[0], x=[-8.], y=[0.], vx=[0.], vy=[150.], ecc=[.8]))
        app = AppTest.from_string(
            "import streamlit as st\nfrom sdw.substructure.ui import render_evaluation\n"
            "render_evaluation(st.session_state['evaluation'], 'fixture_')"
        )
        for rule, hit in ((previous, True), (current, False)):
            with self.subTest(version=rule.criterion_version):
                summary, _, _ = evaluate(samples, criteria=[rule])
                app.session_state["evaluation"] = dict(
                    persistent=False, evaluation_id=rule.criterion_version, metadata=dict(branches={}),
                    summary=summary, criteria_snapshot=presentation_snapshot([rule]),
                )
                app.run()
                self.assertEqual(len(app.exception), 0)
                self.assertEqual(summary.N_hit.iloc[0], int(hit))
                self.assertEqual(r"\lvert v_\phi\rvert < 100" in app.latex[0].value, not hit)
                reference = app.dataframe[0].value.Reference.iloc[0]
                self.assertEqual("Belokurov et al. (2018)" in reference, not hit)
                self.assertEqual(any("历史版本" in message.value for message in app.info), hit)

    def test_new_disk_filters_and_toomre_plot_use_saved_rows(self):
        record=RUNTIME/"disk_criteria_real_request.json"
        if not record.exists():self.skipTest("disk criteria end-to-end result not generated")
        run=APP/"runs/20261203T225709Z_823c7d5e6d"
        if not run.exists():self.skipTest("historical run has been removed; no saved fixture available")
        prefix="sub_"+fingerprint(str(run))[:12]+"_"
        at=AppTest.from_file(str(APP/"app.py"),default_timeout=30)
        at.session_state["view_run"]=str(run)
        at.session_state["_substructure_evaluation"]=read_json(record)["evaluation_path"]
        with patch("sdw.substructure.ui.start_association") as association,patch("sdw.sampling.generate_samples") as sampler,\
             patch("sdw.catalogs.search_gaia") as query,patch("sdw.science.compute_shared") as science:
            at.run();self.assertEqual(len(at.exception),0)
            at.selectbox(key=prefix+"structure").select("mwtd").run()
            self.assertEqual(len(at.exception),0)
            summary = next(table.value for table in at.dataframe if "Compatibility" in table.value.columns)
            self.assertEqual(summary.Compatibility.tolist(), ["0.00%"])
            at.selectbox(key=prefix+"structure").select("vmpd").run()
            self.assertEqual(len(at.exception),0)
            at.selectbox(key=prefix+"vmpd_zhang2024projection").select(1).run()
            next(b for b in at.button if b.label=="绘制已保存的判据结果").click().run()
            self.assertEqual(len(at.exception),0)
            plot=at.session_state["_substructure_plot"]
            self.assertEqual(plot["cid"],"vmpd_zhang2024")
            self.assertEqual(plot["fig"].layout.meta["N_requested"],10000)
            self.assertTrue(any(len(t.x)==181 and t.mode=="lines" for t in plot["fig"].data))
            association.assert_not_called();sampler.assert_not_called();query.assert_not_called();science.assert_not_called()

    def test_existing_results_filter_details_and_plots_do_not_compute_or_query(self):
        run=APP/"runs/20261203T225709Z_823c7d5e6d"
        if not run.exists():self.skipTest("historical run has been removed; no saved fixture available")
        prefix="sub_"+fingerprint(str(run))[:12]+"_"
        at=AppTest.from_file(str(APP/"app.py"),default_timeout=30)
        at.session_state["view_run"]=str(run)
        at.session_state["_substructure_evaluation"]=read_json(RUNTIME/"substructure_real_request.json")["evaluation_path"]
        with patch("sdw.substructure.ui.start_association") as association,patch("sdw.sampling.generate_samples") as sampler,\
             patch("sdw.rv.query_surveys") as rv,patch("sdw.catalogs.search_gaia") as gaia,patch("sdw.science.compute_shared") as science:
            at.run();self.assertEqual(len(at.exception),0)
            self.assertTrue(any(x.value=="Galactic Substructure Association" for x in at.subheader))
            self.assertTrue(any(b.label=="执行子结构关联" for b in at.button))
            at.selectbox(key=prefix+"structure").select("gse").run()
            self.assertEqual(len(at.exception),0)
            at.selectbox(key=prefix+"criterion").select("gse_li24").run()
            next(b for b in at.button if b.label=="绘制已保存的判据结果").click().run()
            self.assertEqual(len(at.exception),0);self.assertTrue(len(at.get("plotly_chart"))>=1)
            at.selectbox(key=prefix+"structure").select("shakti").run()
            next(b for b in at.button if b.label=="绘制已保存的判据结果").click().run()
            self.assertEqual(len(at.exception),0)
            plot=at.session_state["_substructure_plot"]
            self.assertEqual(plot["cid"],"shakti_malhan_rix2024")
            self.assertTrue(any(len(t.x)==5 and t.mode=="lines" for t in plot["fig"].data))
            at.selectbox(key=prefix+"structure").select("mwtd").run()
            self.assertEqual(len(at.exception),0)
            self.assertTrue(any("历史分析尚未包含此子结构" in item.value for item in at.info))
            association.assert_not_called();sampler.assert_not_called();rv.assert_not_called();gaia.assert_not_called();science.assert_not_called()


if __name__=="__main__":unittest.main()
