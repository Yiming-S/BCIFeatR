"""Offline tests using simulated Zenodo releases and temporary repository copies."""

import json
import re
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import call, patch
from urllib.error import HTTPError

import sync_zenodo as sync


ROOT = Path(__file__).resolve().parents[2]
FILES = ("README.md", "pkgdown/index.md", "CITATION.cff", "inst/CITATION")
PROJECT = "10.5281/zenodo.25801326"
TAG = "v99.1.0"
DOI = "10.5281/zenodo.987654321"


def record(tag=TAG, number=987654321):
    doi = f"10.5281/zenodo.{number}"
    return {
        "id": number,
        "status": "published",
        "conceptdoi": PROJECT,
        "doi": doi,
        "metadata": {
            "title": "BCIFeatR",
            "version": tag,
            "publication_date": "2099-01-01",
            "resource_type": {"type": "software"},
            "doi": doi,
            "related_identifiers": [{
                "identifier": f"https://github.com/Yiming-S/BCIFeatR/tree/{tag}",
                "relation": "isSupplementTo",
            }],
        },
    }


class MatchRelease(unittest.TestCase):
    def test_zenodo_receives_only_version_independent_metadata(self):
        metadata = json.loads((ROOT / ".zenodo.json").read_text(encoding="utf-8"))
        self.assertEqual(metadata["upload_type"], "software")
        self.assertEqual(metadata["title"], "BCIFeatR")
        self.assertFalse({"version", "doi", "publication_date", "prereserve_doi"} & metadata.keys())

    def test_select_published_release_matching_main(self):
        tags = ["v99.0.0", TAG]
        self.assertEqual(sync.select_tag("99.1.0", tags, ""), TAG)
        self.assertIsNone(sync.select_tag("99.2.0", tags, ""))
        with self.assertRaises(ValueError):
            sync.select_tag("99.1.0", [], TAG)
        with self.assertRaises(ValueError):
            sync.select_tag("99.1.0", tags, "v99.0.0")
        with self.assertRaises(ValueError):
            sync.select_tag("99.1.0", [TAG, "99.1.0"], "")

    @patch("sync_zenodo.time.sleep")
    @patch("sync_zenodo.fetch_versions")
    def test_wait_for_archive_and_obey_rate_limit(self, fetch, sleep):
        limited = HTTPError(sync.VERSIONS, 429, "Too Many Requests", {"Retry-After": "85"}, None)
        fetch.side_effect = [[record("v99.0.0")], limited, TimeoutError(), [record()]]
        self.assertEqual(sync.wait_for_record(TAG, 4), record())
        self.assertEqual(sleep.call_args_list, [call(15), call(85), call(60)])

    @patch("sync_zenodo.time.sleep")
    @patch("sync_zenodo.fetch_versions", return_value=[])
    def test_timeout_is_reported(self, fetch, sleep):
        with self.assertRaises(RuntimeError):
            sync.wait_for_record(TAG, 3)
        self.assertEqual(fetch.call_count, 3)
        self.assertEqual(sleep.call_count, 2)

    def test_tags(self):
        self.assertEqual(sync.parse_tag("v0.4.1"), "0.4.1")
        self.assertEqual(sync.parse_tag("99.10.0"), "99.10.0")
        for tag in ("", "v", "v1..0", "v1.2.3-rc1", "release/1.2.3", "v1.2.3\n"):
            with self.subTest(tag=tag), self.assertRaises(ValueError):
                sync.parse_tag(tag)

    def test_match_exact_tag_in_any_position(self):
        old = record("v99.0.0", 987654320)
        new = record("v99.2.0", 987654322)
        self.assertIsNone(sync.find_record([new, old], TAG))
        target = record()
        target["metadata"]["version"] = "99.1.0"
        target["metadata"]["related_identifiers"].insert(0, {"identifier": "other"})
        self.assertEqual(sync.find_record([new, target, old], TAG), target)
        self.assertEqual(sync.find_record([record("99.1.0")], "99.1.0"), record("99.1.0"))

    def test_reject_wrong_or_unpublished_records(self):
        for change in ({"status": "draft"}, {"conceptdoi": DOI}, {"id": 123},
                       {"doi": PROJECT}, {"doi": "10.5281/zenodo.987654322"}):
            with self.subTest(change=change):
                self.assertIsNone(sync.find_record([{**record(), **change}], TAG))
        self.assertIsNone(sync.find_record([record(TAG, 25801326)], TAG))
        for change in ({"version": "v99.1.1"}, {"doi": PROJECT},
                       {"resource_type": {"type": "dataset"}}, {"related_identifiers": []}):
            with self.subTest(change=change):
                row = record()
                row["metadata"].update(change)
                self.assertIsNone(sync.find_record([row], TAG))

    def test_require_exact_repository_tag_and_relation(self):
        for change in ({"identifier": f"https://github.com/Other/BCIFeatR/tree/{TAG}"},
                       {"identifier": f"https://github.com/Yiming-S/BCIFeatR/tree/{TAG}0"},
                       {"relation": "isPartOf"}):
            with self.subTest(change=change):
                row = record()
                row["metadata"]["related_identifiers"][0].update(change)
                self.assertIsNone(sync.find_record([row], TAG))

    def test_ambiguous_release(self):
        with self.assertRaises(ValueError):
            sync.find_record([record(), record(TAG, 987654322)], TAG)


class UpdateCitations(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        for name in (*FILES, "DESCRIPTION"):
            dest = self.root / name
            dest.parent.mkdir(exist_ok=True)
            shutil.copyfile(ROOT / name, dest)
        self.set_version("99.1.0")

    def set_version(self, version):
        file = self.root / "DESCRIPTION"
        text = re.sub(r"(?m)^Version: .+$", f"Version: {version}", file.read_text(encoding="utf-8"))
        file.write_text(text, encoding="utf-8")

    def contents(self):
        return {f: (self.root / f).read_text(encoding="utf-8") for f in (*FILES, "DESCRIPTION")}

    def test_new_version_and_idempotence(self):
        before = self.contents()
        self.assertCountEqual(sync.update_files(self.root, TAG, record()), FILES)
        after = self.contents()
        self.assertEqual(before["DESCRIPTION"], after["DESCRIPTION"])
        for name in FILES:
            self.assertIn(DOI, after[name], name)
            self.assertIn("99.1.0", after[name], name)
        for name in ("README.md", "pkgdown/index.md"):
            self.assertIn(f"https://doi.org/{PROJECT}", after[name])
            self.assertIn(f"https://doi.org/{DOI}", after[name])
        self.assertIn("2099", after["README.md"])
        self.assertIn("2099", after["inst/CITATION"])
        self.assertIn("2099-01-01", after["CITATION.cff"])
        self.assertIn(PROJECT, after["CITATION.cff"])
        benchmark = re.compile(r"## Real-data validation\n.*?<!-- end benchmark table -->", re.S)
        self.assertEqual(benchmark.search(before["README.md"]).group(),
                         benchmark.search(after["README.md"]).group())
        self.assertEqual(sync.update_files(self.root, TAG, record()), [])
        self.assertEqual(self.contents(), after)

    def assert_rejected_without_writes(self):
        before = self.contents()
        with self.assertRaises(ValueError):
            sync.update_files(self.root, TAG, record())
        self.assertEqual(self.contents(), before)

    def test_main_has_moved_to_a_newer_version(self):
        self.set_version("99.2.0")
        self.assert_rejected_without_writes()

    def test_broken_template_aborts_all_edits(self):
        (self.root / "inst/CITATION").write_text("# Missing citation block\n", encoding="utf-8")
        self.assert_rejected_without_writes()

    def test_missing_or_duplicate_citation_markers(self):
        file = self.root / "README.md"
        text = file.read_text(encoding="utf-8")
        for replacement in ("", "<!-- zenodo-citation -->\n<!-- zenodo-citation -->"):
            file.write_text(text.replace("<!-- zenodo-citation -->", replacement), encoding="utf-8")
            self.assert_rejected_without_writes()
