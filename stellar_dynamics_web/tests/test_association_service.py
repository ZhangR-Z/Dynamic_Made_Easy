"""Identity, caching and export checks with explicitly synthetic observations.

No live requests, orbit integrations, action calculations or scientific catalogue
changes are performed by these tests.
"""
import copy
import io
import json
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import Mock, patch

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sdw.associations import service
from sdw.paths import APP, RUNTIME


SID3 = "2546607403970841472"
SID4 = "2546607403970841473"
SID2 = "6000000000000000001"
PROFILE = "zhang2024_mcmillan17"
UID = "synthetic-paper:main:001"


def catalogue_fixture():
    # Follow the real reference-profile contract, rather than inventing a
    # potential-name-only approval fixture which the service should reject.
    profiles = json.loads((APP / "reference_data/associations/profiles.json").read_text())
    profile = copy.deepcopy(profiles[PROFILE])
    members = pd.DataFrame([
        dict(gaia_source_id=SID3, identifier_family="EDR3_DR3", kind="dtg", catalogue_id="synthetic-paper", group_key=UID),
        dict(gaia_source_id=SID2, identifier_family="DR2", kind="dtg", catalogue_id="synthetic-paper", group_key=UID),
    ])
    groups = pd.DataFrame([dict(group_key=UID, group_uid=UID, kind="dtg", catalogue_id="synthetic-paper",
                                group_name="001", display_name="001", substructure="fixture-only")])
    model = dict(group_uid=UID, group_key=UID, paper_id="synthetic-paper", kind="dtg",
                 group_name="001", display_name="001", substructure="fixture-only", n_reference=8,
                 fields=["E", "jr", "jphi", "jz"], center=dict(E=0., jr=0., jphi=0., jz=0.),
                 scales=dict(E=1., jr=1., jphi=1., jz=1.), reference_profile_id=PROFILE, status="ready")
    return dict(manifest=dict(version="service-test-fixture-v1", coverage=dict(dtg=1, stream=0)),
                members=members, groups=groups, models=[model], profiles={PROFILE: profile})


def result_fixture(persistent=False, path=None):
    frame = pd.DataFrame(dict(sample_id=[2, 0, 1], ra=[180.]*3, dec=[0.]*3, distance=[1.]*3,
                              pmra=[0.]*3, pmdec=[0.]*3, rv=[-3., 0., 3.01], input_valid=[True]*3,
                              source_id=[SID3]*3))
    for column in ("input_sha256", "dyn_input_sha256", "action_input_sha256"):
        frame[column] = ["fixture-row-2", "fixture-row-0", "fixture-row-1"]
    result = dict(
        run_id="synthetic-service-test", persistent=persistent,
        config=dict(n_samples=3, target=dict(source_id=SID3, release="DR3"),
                    final_rv=dict(value=0., error=1.), branches=[dict(key="custom")],
                    potential=dict(ini_text="; synthetic export fixture only\n")),
        status=dict(state="complete"), metadata={}, samples={"custom": frame},
        inputs={"custom": frame.copy(deep=True)}, summaries={}, plots={}, raw_queries={},
    )
    if path is not None:
        result["path"] = Path(path)
    return result


def fake_reference_features(original, solar, n_requested=None):
    # These are deterministic placeholders for testing the service plumbing,
    # never stellar dynamical results.
    out = original[["sample_id", "input_valid"]].copy()
    out["E"] = original.rv.to_numpy()
    for name in ("jr", "jphi", "jz"):
        out[name] = 0.
    return out, dict(same_observations_verified=True, resampled=False,
                     orbit_integration=False, synthetic_fixture=True)


class AssociationServiceTests(unittest.TestCase):
    def test_model_edits_invalidate_cache_without_manifest_version_change(self):
        cat = catalogue_fixture()
        result = result_fixture()
        with patch.object(service, "load_catalogue", return_value=cat), \
             patch.object(service, "reference_features", side_effect=fake_reference_features) as convert:
            first = service.evaluate_result(result)
            cat["models"][0]["center"]["E"] = 100.
            second = service.evaluate_result(result)
        self.assertNotEqual(first["evaluation_id"], second["evaluation_id"])
        self.assertEqual(convert.call_count, 2)
        self.assertEqual(second["summary"].iloc[0].N_hit, 0)

    def test_derived_identity_is_explicitly_a_candidate(self):
        cat = catalogue_fixture()
        cat["members"]["identity_method"] = "derived_exact_name_or_declared_alias"
        client = Mock(); client.query.return_value = dict(rows=[])
        with patch.object(service, "load_catalogue", return_value=cat):
            found = service.query_memberships(dict(source_id=SID3, release="DR3"), client=client)
        self.assertEqual(found["status"], "candidate_identity_matches")
        self.assertTrue(found["matches"].identity_status.eq("candidate_derived_identity").all())
        self.assertTrue(found["matches"].identity_display.str.contains("补链").all())

    def test_named_profile_must_also_be_verified(self):
        cat = catalogue_fixture(); cat["profiles"][PROFILE]["status"] = "reference_unverified"
        with patch.object(service, "load_catalogue", return_value=cat), \
             patch.object(service, "reference_features") as convert:
            out = service.evaluate_result(result_fixture())
        convert.assert_not_called()
        self.assertTrue(out["summary"].N_unresolved.eq(3).all())

    def test_exact_dr3_match_survives_dr2_request_failure(self):
        cat = catalogue_fixture(); client = Mock()
        client.query.side_effect = RuntimeError("synthetic DR2 outage")
        with patch.object(service, "load_catalogue", return_value=cat):
            found = service.query_memberships(dict(source_id=SID3, release="DR3"), client=client)
        self.assertEqual(found["status"], "matched_partial_coverage")
        self.assertEqual(found["matches"].matched_source_id.tolist(), [SID3])
        self.assertEqual(found["matches"].identity_match_method.tolist(), ["same_release_exact_ID"])
        self.assertEqual(found["metadata"]["links"][0]["status"], "request_failed")
        self.assertIn(SID3, client.query.call_args.args[0])

    def test_unique_dr2_official_link_adds_without_replacing_dr3(self):
        cat = catalogue_fixture(); client = Mock()
        client.query.return_value = dict(rows=[dict(dr2_source_id=SID2)])
        with patch.object(service, "load_catalogue", return_value=cat):
            found = service.query_memberships(dict(source_id=SID3, release="DR3"), client=client)
        self.assertEqual(found["status"], "matched")
        self.assertEqual(set(found["matches"].matched_source_id), {SID3, SID2})
        self.assertEqual(found["metadata"]["links"][0]["status"], "unique")

    def test_dr4_one_to_many_never_guesses_a_dr3_identity(self):
        cat = catalogue_fixture(); client = Mock()
        with patch.object(service, "load_catalogue", return_value=cat), patch("sdw.catalogs.dr3_links", return_value=dict(
            rows=[dict(dr3_source_id=SID3, probable_match=True),
                  dict(dr3_source_id="2546607403970841474", probable_match=True)])):
            found = service.query_memberships(dict(source_id=SID4, release="DR4"), client=client)
        self.assertTrue(found["matches"].empty)
        self.assertEqual(found["status"], "identity_unresolved")
        client.query.assert_not_called()

    def test_dr4_unique_link_preserves_precise_strings(self):
        cat = catalogue_fixture(); client = Mock()
        client.query.return_value = dict(rows=[])
        with patch.object(service, "load_catalogue", return_value=cat), patch("sdw.catalogs.dr3_links", return_value=dict(
            rows=[dict(dr3_source_id=SID3, probable_match=True)])):
            found = service.query_memberships(dict(source_id=SID4, release="DR4"), client=client)
        self.assertEqual(found["matches"].matched_source_id.tolist(), [SID3])
        self.assertEqual(found["metadata"]["target"]["source_id"], SID4)
        self.assertIsInstance(found["metadata"]["links"][0]["rows"][0]["dr3_source_id"], str)
        self.assertEqual(found["matches"].identity_match_method.iloc[0], "official_unique_DR4_DR3_ID_link")

    def test_false_probable_match_and_numeric_target_are_not_exact_matches(self):
        cat = catalogue_fixture(); client = Mock()
        for value in (int(SID3), float(SID3)):
            with self.assertRaisesRegex(ValueError, "字符串"):
                service.query_memberships(dict(source_id=value, release="DR3"), client=client)
        with patch.object(service, "load_catalogue", return_value=cat), patch("sdw.catalogs.dr3_links", return_value=dict(
            rows=[dict(dr3_source_id=SID3, probable_match=False)])):
            found = service.query_memberships(dict(source_id=SID4, release="DR4"), client=client)
        self.assertTrue(found["matches"].empty)
        client.query.assert_not_called()

    def test_same_id_can_return_dtg_and_future_stream_assignments(self):
        cat = catalogue_fixture()
        cat["members"] = pd.concat([cat["members"], pd.DataFrame([dict(gaia_source_id=SID3,
            identifier_family="EDR3_DR3", kind="stream", catalogue_id="stream-paper", group_key="stream-paper:stream1")])], ignore_index=True)
        cat["groups"] = pd.concat([cat["groups"], pd.DataFrame([dict(kind="stream", catalogue_id="stream-paper",
            group_key="stream-paper:stream1", group_name="fixture stream")])], ignore_index=True)
        client = Mock(); client.query.return_value = dict(rows=[])
        with patch.object(service, "load_catalogue", return_value=cat):
            found = service.query_memberships(dict(source_id=SID3, release="DR3"), client=client)
        self.assertEqual(set(found["matches"].kind), {"dtg", "stream"})

    def test_evaluate_memory_reuses_joint_rows_without_writing(self):
        result = result_fixture(); original = result["samples"]["custom"].copy(deep=True)
        with patch.object(service, "load_catalogue", return_value=catalogue_fixture()), \
             patch.object(service, "reference_features", side_effect=fake_reference_features) as features, \
             patch.object(service, "save_result_evaluation") as save:
            out = service.evaluate_result(result)
        save.assert_not_called()
        self.assertEqual(features.call_count, 1)
        pd.testing.assert_frame_equal(result["samples"]["custom"], original)
        self.assertEqual(out["flags"]["custom"].sample_id.tolist(), [2, 0, 1])
        self.assertEqual(out["flags"]["custom"][UID].tolist(), [1, 1, 0])
        row = out["summary"].iloc[0]
        self.assertEqual((row.N_requested, row.N_hit, row.N_fail), (3, 2, 1))

    def test_fingerprint_detects_actual_row_changes_and_reuses_unchanged_results(self):
        result = result_fixture(); cat = catalogue_fixture()
        with patch.object(service, "load_catalogue", return_value=cat), \
             patch.object(service, "reference_features", side_effect=fake_reference_features) as features:
            first = service.evaluate_result(result)
            second = service.evaluate_result(result)
            self.assertIs(first, second)
            self.assertEqual(features.call_count, 1)
            result["samples"]["custom"].loc[0, "rv"] = 0.
            result["inputs"]["custom"].loc[0, "rv"] = 0.
            third = service.evaluate_result(result)
            self.assertNotEqual(first["evaluation_id"], third["evaluation_id"])
            self.assertEqual(features.call_count, 2)

    def test_invalid_input_output_rows_and_changed_input_hashes_are_rejected(self):
        result = result_fixture()
        result["inputs"]["custom"].loc[0, "rv"] += 1.
        with patch.object(service, "load_catalogue", return_value=catalogue_fixture()):
            with self.assertRaisesRegex(ValueError, "输入与输出"):
                service.evaluate_result(result)
        result = result_fixture()
        with patch.object(service, "load_catalogue", return_value=catalogue_fixture()), \
             patch.object(service, "reference_features", side_effect=fake_reference_features):
            service.evaluate_result(result)
            result["samples"]["custom"].loc[0, "action_input_sha256"] = "different-row-provenance"
            with self.assertRaisesRegex(ValueError, "输入指纹"):
                service.evaluate_result(result)

    def test_unverified_reference_and_failed_conversion_preserve_unknowns(self):
        for mode in ("unverified", "conversion-failure"):
            result = result_fixture(); cat = catalogue_fixture()
            if mode == "unverified":
                cat["profiles"][PROFILE]["solar"]["R0"] += 1.
            with patch.object(service, "load_catalogue", return_value=cat), \
                 patch.object(service, "reference_features", side_effect=RuntimeError("fixture failure")) as features:
                out = service.evaluate_result(result)
            self.assertEqual(out["summary"].iloc[0].N_unresolved, 3)
            self.assertEqual(out["summary"].iloc[0].N_fail, 0)
            if mode == "unverified":
                features.assert_not_called()

    def test_non_ready_model_is_not_approved_by_a_ready_profile(self):
        cat = catalogue_fixture(); cat["models"][0]["status"] = "excluded_by_author"
        with patch.object(service, "load_catalogue", return_value=cat), \
             patch.object(service, "reference_features", side_effect=fake_reference_features):
            out = service.evaluate_result(result_fixture())
        self.assertEqual(out["summary"].iloc[0].N_unresolved, 3)
        self.assertEqual(out["summary"].iloc[0].N_hit, 0)

    def test_persistent_round_trip_keeps_labels_and_mc_pairing(self):
        with tempfile.TemporaryDirectory(prefix="association-service-test-", dir=RUNTIME / "tmp") as directory:
            result = result_fixture(persistent=True, path=directory)
            with patch.object(service, "load_catalogue", return_value=catalogue_fixture()), \
                 patch.object(service, "reference_features", side_effect=fake_reference_features):
                out = service.evaluate_result(result)
            self.assertTrue((Path(directory) / "associations/latest.json").exists())
            fresh = {key: value for key, value in result.items() if key != "literature_association"}
            loaded = service.load_result_evaluation(fresh)
            self.assertEqual(loaded["evaluation_id"], out["evaluation_id"])
            self.assertEqual(loaded["summary"].group_name.tolist(), ["001"])
            pd.testing.assert_frame_equal(loaded["flags"]["custom"], out["flags"]["custom"])
            pd.testing.assert_frame_equal(loaded["reference_samples"]["custom"][PROFILE], out["reference_samples"]["custom"][PROFILE])

    def test_empty_model_catalogue_can_be_saved_and_loaded(self):
        cat = catalogue_fixture(); cat["models"] = []
        with tempfile.TemporaryDirectory(prefix="association-empty-test-", dir=RUNTIME / "tmp") as directory:
            result = result_fixture(persistent=True, path=directory)
            with patch.object(service, "load_catalogue", return_value=cat):
                out = service.evaluate_result(result)
            loaded = service.load_result_evaluation(result)
            self.assertTrue(out["summary"].empty)
            self.assertTrue(loaded["summary"].empty)

    def test_evaluation_exports_include_reload_index_and_same_sample_ids(self):
        with patch.object(service, "load_catalogue", return_value=catalogue_fixture()), \
             patch.object(service, "reference_features", side_effect=fake_reference_features):
            out = service.evaluate_result(result_fixture())
        files = dict(service.evaluation_files(out))
        self.assertTrue({"summary.csv", "metadata.json", "index.json", "flags_0.parquet", "reference_0_0.parquet"}.issubset(files))
        index = json.loads(files["index.json"])
        self.assertEqual(index["branches"], ["custom"])
        flags = pd.read_parquet(io.BytesIO(files["flags_0.parquet"]))
        self.assertEqual(flags.sample_id.tolist(), [2, 0, 1])

    def test_unsaved_run_zip_includes_association_files_without_disk_writes(self):
        from sdw.memory_exports import bundle
        result = result_fixture()
        with patch.object(service, "load_catalogue", return_value=catalogue_fixture()), \
             patch.object(service, "reference_features", side_effect=fake_reference_features), \
             patch.object(service, "save_result_evaluation") as save:
            out = service.evaluate_result(result)
            archive = bundle(result)
        save.assert_not_called()
        with zipfile.ZipFile(io.BytesIO(archive)) as zipped:
            prefix = "associations/" + out["evaluation_id"] + "/"
            self.assertIn(prefix + "summary.csv", zipped.namelist())
            self.assertIn(prefix + "flags_0.parquet", zipped.namelist())
            self.assertIn("associations/latest.json", zipped.namelist())
            self.assertEqual(json.loads(zipped.read(prefix + "index.json"))["branches"], ["custom"])


if __name__ == "__main__":
    unittest.main()
