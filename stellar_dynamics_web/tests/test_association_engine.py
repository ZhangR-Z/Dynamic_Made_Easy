"""Joint-box logic fixtures are synthetic and are not stellar conclusions."""
import copy
import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sdw.associations.engine import evaluate_box_models


def model(**updates):
    result = dict(group_uid="paper:main:group1", group_name="Group1", kind="dtg",
                  fields=["E", "Jphi"], center={"E": 0.0, "Jphi": 0.0},
                  scale={"E": 1.0, "Jphi": 2.0}, n_reference=8, compatible=True,
                  reference_profile_id="verified-test-profile")
    result.update(updates)
    return result


def evaluate(frame, reference=None, **options):
    return evaluate_box_models(pd.DataFrame(frame), [reference or model()], **options)


class AssociationEngineTests(unittest.TestCase):
    def test_inclusive_boundaries_and_same_row_joint_decision(self):
        table, flags, meta = evaluate(dict(sample_id=[10, 4, 99, 1, 2],
            E=[-3, 3, 3.001, 0, 0], Jphi=[-6, 6, 0, 6.001, 0]))
        self.assertEqual(flags.sample_id.tolist(), [10, 4, 99, 1, 2])
        self.assertEqual(flags[model()["group_uid"]].tolist(), [1, 1, 0, 0, 1])
        self.assertEqual(int(table.iloc[0].N_hit), 3)
        self.assertAlmostEqual(table.iloc[0].fraction, 3 / 5)
        self.assertEqual(meta["sigma_multiplier"], 3)
        # Marginal passes in different rows must not create one joint pass.
        _, flags, _ = evaluate(dict(sample_id=[0, 1], E=[0, 4], Jphi=[7, 0]))
        self.assertEqual(flags[model()["group_uid"]].tolist(), [0, 0])

    def test_missing_values_are_not_reindexed_or_counted_as_outside(self):
        table, flags, _ = evaluate(dict(sample_id=[2, 7, 9, 15],
            E=[0, np.nan, 99, 0], Jphi=[0, 0, np.nan, 99]))
        self.assertEqual(flags[model()["group_uid"]].tolist(), [1, -1, -1, 0])
        row = table.iloc[0]
        self.assertEqual((row.N_requested, row.N_hit, row.N_fail, row.N_unresolved), (4, 1, 1, 2))
        self.assertTrue(pd.isna(row.fraction))
        self.assertEqual((row.fraction_lower_bound, row.fraction_upper_bound), (.25, .75))

    def test_explicit_input_failures_preserved(self):
        table, flags, _ = evaluate(dict(sample_id=[0, 1, 2, 3], E=[0]*4, Jphi=[0]*4,
                                       input_valid=[True, False, None, "false"]))
        self.assertEqual(flags[model()["group_uid"]].tolist(), [1, -1, -1, -1])
        self.assertEqual(table.iloc[0].N_evaluable, 1)

    def test_profile_requires_explicit_approval(self):
        ref = model(); ref.pop("compatible")
        table, flags, _ = evaluate(dict(sample_id=[0], E=[0], Jphi=[0]), ref)
        self.assertEqual(table.iloc[0].status, "profile_not_comparable")
        self.assertEqual(flags[ref["group_uid"]].iloc[0], -1)
        table, _, _ = evaluate(dict(sample_id=[0], E=[0], Jphi=[0]), ref,
            comparable={ref["group_uid"]: {"compatible": True, "reason": "verified exact configuration"}})
        self.assertEqual(table.iloc[0].fraction, 1)

    def test_profile_mismatch_reason_preserved(self):
        uid = model()["group_uid"]
        table, _, _ = evaluate(dict(sample_id=[0], E=[0], Jphi=[0]),
            comparable={uid: {"compatible": False, "reason": "different potential energy zero"}})
        self.assertEqual(table.iloc[0].reason, "different potential energy zero")
        self.assertEqual(table.iloc[0].N_unresolved, 1)

    def test_invalid_width_and_missing_field(self):
        for width in [0, -1, np.nan, np.inf]:
            table, _, _ = evaluate(dict(sample_id=[0], E=[0], Jphi=[0]),
                model(scale={"E": width, "Jphi": 1}))
            self.assertEqual(table.iloc[0].status, "invalid_reference_model")
            self.assertEqual(table.iloc[0].N_fail, 0)
        table, _, _ = evaluate(dict(sample_id=[0], E=[0]))
        self.assertEqual(table.iloc[0].status, "missing_comparison_fields")

    def test_profile_check_does_not_import_or_guess_potential(self):
        ref = model(compatible=False, reference_profile_id="McMillan2017")
        table, _, _ = evaluate(dict(sample_id=[0], E=[0], Jphi=[0]), ref)
        self.assertEqual(table.iloc[0].N_hit, 0)
        self.assertEqual(table.iloc[0].N_unresolved, 1)

    def test_prefilter_preserves_complete_and_partial_decisions(self):
        rng = np.random.default_rng(42)
        frame = pd.DataFrame(dict(sample_id=np.arange(1001), E=rng.normal(size=1001),
                                  Jphi=rng.normal(size=1001)))
        frame.loc[2, "E"] = np.nan
        models = [model(), model(group_uid="far", center={"E": 100, "Jphi": 100}),
                  model(group_uid="tail", center={"E": 6, "Jphi": 0})]
        frame.loc[1000, ["E", "Jphi"]] = [9, 0]  # Tail must never be clipped by quantiles.
        a, flags_a, meta = evaluate_box_models(frame, models, prefilter=True)
        b, flags_b, _ = evaluate_box_models(frame, models, prefilter=False)
        pd.testing.assert_frame_equal(flags_a, flags_b)
        pd.testing.assert_frame_equal(a.drop(columns="prefilter_rejected"), b.drop(columns="prefilter_rejected"))
        self.assertEqual(meta["n_prefilter_rejected"], 1)
        self.assertEqual(int(flags_a["tail"].iloc[-1]), 1)

    def test_prefilter_disjoint_with_boundary_contact(self):
        frame = dict(sample_id=[0], E=[3], Jphi=[6])
        row, _, meta = evaluate(frame)
        self.assertEqual(row.iloc[0].N_hit, 1)
        self.assertEqual(meta["n_prefilter_rejected"], 0)

    def test_original_samples_and_models_not_mutated(self):
        frame = pd.DataFrame(dict(sample_id=[0], E=[0], Jphi=[0]))
        original = frame.copy(deep=True); ref = model(); before = copy.deepcopy(ref)
        evaluate_box_models(frame, [ref])
        pd.testing.assert_frame_equal(frame, original)
        self.assertEqual(ref, before)

    def test_group_key_scale_aliases_arrays_and_new_catalogue_kind(self):
        ref = model(kind="stream", group_uid="stream_paper:track:1")
        ref["group_key"] = ref.pop("group_uid"); ref["mu"] = [0, 0]; ref.pop("center")
        ref["scales"] = [1, 2]; ref.pop("scale")
        row, _, _ = evaluate(dict(sample_id=["s1"], E=[0], Jphi=[0]), ref)
        self.assertEqual(row.iloc[0].kind, "stream")
        self.assertEqual(row.iloc[0].fraction, 1)

    def test_ids_empty_models_and_optional_flag_storage(self):
        for bad in [dict(E=[0]), dict(sample_id=[0, 0], E=[0, 0]), dict(sample_id=[None], E=[0])]:
            with self.assertRaises(ValueError):
                evaluate_box_models(pd.DataFrame(bad), [])
        frame = pd.DataFrame(dict(sample_id=["original-id"], E=[0], Jphi=[0]))
        table, flags, meta = evaluate_box_models(frame, [])
        self.assertTrue(table.empty); self.assertEqual(meta["n_models"], 0)
        self.assertEqual(flags.sample_id.tolist(), ["original-id"])
        _, flags, _ = evaluate_box_models(frame, [model()], include_flags=False)
        self.assertEqual(list(flags), ["sample_id"])
        with self.assertRaisesRegex(ValueError, "重复"):
            evaluate_box_models(frame, [model(), model()])

    def test_mapping_of_models(self):
        ref = model(); ref.pop("group_uid")
        summary, _, _ = evaluate_box_models(pd.DataFrame(dict(sample_id=[0], E=[0], Jphi=[0])), {"by-key": ref},
            comparable={"by-key": True})
        self.assertEqual(summary.iloc[0].group_uid, "by-key")
        self.assertEqual(summary.iloc[0].fraction, 1)


if __name__ == "__main__":
    unittest.main()
