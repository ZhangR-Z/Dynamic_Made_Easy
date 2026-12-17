"""Downloads, cache manifests and both ZIP APIs retain the same run files."""
import io
from pathlib import Path
import sys
import tempfile
import unittest
import zipfile
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from sdw.paths import RUNTIME
from sdw.storage import _create_run_directory,run_files,zip_run
from sdw.ui_helpers import manifest,prepare_bundle


class RunFileTests(unittest.TestCase):
    def test_run_names_support_custom_names_and_avoid_overwrites(self):
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp, patch("sdw.storage.RUNS", Path(tmp)):
            automatic = _create_run_directory("  ")
            self.assertRegex(automatic.name, r"^\d{8}T\d{6}Z_[0-9a-f]{10}$")
            named = _create_run_directory(" 星流测试 A.zip ")
            self.assertEqual(named.name, "星流测试 A")
            (named / "config.json").write_text("existing")
            self.assertEqual(_create_run_directory("星流测试 A").name, "星流测试 A-2")
            self.assertEqual((named / "config.json").read_text(), "existing")
            for invalid in ("../逃逸", "folder/run", r"folder\run", ".zip", "坏\n名称"):
                with self.subTest(name=invalid), self.assertRaises(ValueError):
                    _create_run_directory(invalid)

    def test_file_lists_and_archives_exclude_links_and_temporary_files(self):
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            base=Path(tmp);run=base/'run';(run/'nested').mkdir(parents=True)
            expected={'config.json':b'{"source_id":"5853498713190525697"}',
                      'nested/data.json':b'{"measurement":12.5}',
                      'status.json':b'{"state":"complete"}'}
            for name,data in expected.items():(run/name).write_bytes(data)
            (run/'unfinished.tmp').write_bytes(b'partial output')
            outside=base/'outside.json';outside.write_bytes(b'not part of the run')
            (run/'linked.json').symlink_to(outside)
            names=sorted(expected)
            self.assertEqual([str(p.relative_to(run)) for p in run_files(run)],names)
            self.assertEqual([item[0] for item in manifest(run)],names)
            cached=prepare_bundle(run)
            try:
                for archive_source in (io.BytesIO(zip_run(run)),cached['path']):
                    with zipfile.ZipFile(archive_source) as archive:
                        self.assertEqual(archive.namelist(),names)
                        for name in names:self.assertEqual(archive.read(name),expected[name])
            finally:
                Path(cached['path']).unlink()


if __name__=='__main__':unittest.main()
