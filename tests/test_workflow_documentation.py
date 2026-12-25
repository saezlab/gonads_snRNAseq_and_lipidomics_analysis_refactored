"""Test the workflow and manuscript documentation checks with small files."""
import csv
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts/maintenance"))
import build_workflow_documentation as docs
import build_analysis_index as index


class InputAvailability(unittest.TestCase):
    def test_label_ignores_untracked_files_the_checkout_happens_to_hold(self):
        """Availability states what Git ships, so no label may move with the working directory.

        Before this was enforced, a clean clone reported "Shipped in Git" for a
        group whose ignored payload was simply absent, while the same commit in a
        populated checkout reported the group as mixed.
        """
        item = {"paths": ["tracked.csv", "cache.rds", "ignored_outputs/"]}
        for present in ([], ["cache.rds"], ["ignored_outputs/part.csv"],
                        ["cache.rds", "ignored_outputs/part.csv", "ignored_outputs/extra.csv"]):
            with tempfile.TemporaryDirectory() as folder, self.subTest(present=present):
                root = Path(folder)
                (root / "tracked.csv").write_text("gene,sample\nA,1\n")
                for name in present:
                    (root / name).parent.mkdir(parents=True, exist_ok=True)
                    (root / name).write_text("local only\n")
                with mock.patch.object(docs, "ROOT", root):
                    state, shipped = docs.availability(item, {"paths": {}}, {"tracked.csv"})
                self.assertEqual(state, "Mixed: some files are local-only")
                self.assertEqual(shipped, ["tracked.csv"])

    def test_directory_resolves_from_the_index_without_the_directory_on_disk(self):
        item = {"paths": ["data/transport/"]}
        with tempfile.TemporaryDirectory() as folder, mock.patch.object(docs, "ROOT", Path(folder)):
            tracked = {"data/transport/one.csv", "data/transport/deep/two.csv", "data/other.csv"}
            state, shipped = docs.availability(item, {"paths": {}}, tracked)
            self.assertEqual(state, "Shipped in Git")
            self.assertEqual(shipped, ["data/transport/deep/two.csv", "data/transport/one.csv"])
            state, _ = docs.availability({"paths": ["data/absent/"]}, {"paths": {}}, tracked)
            self.assertEqual(state, "Local-only; restore or regenerate")

    def test_partial_file_group_is_not_complete(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / "present.csv").write_text("gene,sample\nA,1\n")
            with mock.patch.object(docs, "ROOT", root):
                state, _ = docs.availability(
                    {"paths": ["present.csv", "absent.csv"]}, {"paths": {}}, {"present.csv"})
            self.assertEqual(state, "Mixed: some files are local-only")

    def test_transport_requires_every_payload_and_registry_resolution(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / "manifest.json").write_text(json.dumps({
                "format": "pseudobulk_csv", "files": [{"file": "part.csv"}]}))
            registry = {"paths": {"transport": "manifest.json"}}
            item = {"registry_keys": ["transport"]}
            with mock.patch.object(docs, "ROOT", root):
                state, _ = docs.availability(item, registry, {"manifest.json"})
                self.assertEqual(state, "Mixed: some files are local-only")
                # An unshipped payload stays unshipped once a local copy appears.
                (root / "part.csv").write_text("gene,sample\nA,1\n")
                state, _ = docs.availability(item, registry, {"manifest.json"})
                self.assertEqual(state, "Mixed: some files are local-only")
                state, _ = docs.availability(item, registry, {"manifest.json", "part.csv"})
                self.assertEqual(state, "Shipped in Git")

    def test_runtime_resources_have_explicit_classification(self):
        with tempfile.TemporaryDirectory() as folder, mock.patch.object(docs, "ROOT", Path(folder)):
            state, _ = docs.availability({"resources": ["pypath homology lookup"]}, {"paths": {}}, set())
            self.assertEqual(state, "External package/resource")
            state, _ = docs.availability({"paths": ["<external-root>/matrix.csv"]}, {"paths": {}}, set())
            self.assertEqual(state, "External / runtime-supplied")

    def test_runtime_placeholder_does_not_hide_missing_local_dependency(self):
        with tempfile.TemporaryDirectory() as folder, mock.patch.object(docs, "ROOT", Path(folder)):
            item = {"paths": ["absent.csv", "<external-root>/matrix.csv"]}
            state, shipped = docs.availability(item, {"paths": {}}, set())
            self.assertEqual(state, "Local-only; restore or regenerate; also runtime/external paths")
            self.assertEqual(shipped, [])
            (Path(folder) / "present.csv").write_text("gene,sample\nA,1\n")
            item["paths"].append("present.csv")
            state, shipped = docs.availability(item, {"paths": {}}, {"present.csv"})
            self.assertEqual(state, "Mixed: some files are local-only; also runtime/external paths")
            self.assertEqual(shipped, ["present.csv"])


class WorkflowIdentifiers(unittest.TestCase):
    def check_contract(self, producer="curated", calls=None):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            entry = "scripts/workflows/example.R"
            (root / entry).parent.mkdir(parents=True)
            (root / entry).write_text("# Contract fixture; never executed.\n")
            workflow = {
                "id": "01", "name": "Fixture", "entrypoints": [entry],
                "purpose": "Check declared dependency IDs", "status": "Fixture",
                "validation": "No execution", "overwrite": "No writes",
                "calls": calls or [],
                "inputs": [{"name": "Resource", "resources": ["fixture resource"],
                            "producer": producer, "mode": "all", "role": "Fixture",
                            "availability_note": "Synthetic external resource"}],
            }
            with mock.patch.object(docs, "ROOT", root):
                return docs.check_spec({"workflows": [workflow]}, {"paths": {}}, {entry})

    def test_known_workflow_and_reserved_producers_are_accepted(self):
        for producer in ("01", "curated", "external", "frozen"):
            with self.subTest(producer=producer):
                self.assertTrue(self.check_contract(producer, ["01"])["source_and_registry_contracts_checked"])

    def test_unknown_producer_is_rejected(self):
        with self.assertRaisesRegex(AssertionError, "Unknown producer ID"):
            self.check_contract("UNKNOWN_WORKFLOW")

    def test_unknown_call_is_rejected(self):
        with self.assertRaisesRegex(AssertionError, "Unknown called workflow ID"):
            self.check_contract(calls=["UNKNOWN_CALL"])


class ManuscriptIndex(unittest.TestCase):
    def test_code_snapshot_tracks_workflow_and_shared_edits(self):
        mapped = "scripts/workflows/ko.R"
        shared = "scripts/config/plotting_themes.R"
        local = "results/runs/local.json"
        workflow = {"id": "11", "entrypoints": [mapped], "evidence": [mapped + ":1-3"]}
        with tempfile.TemporaryDirectory() as folder, mock.patch.object(docs, "ROOT", Path(folder)):
            for name in (mapped, shared, local):
                path = Path(folder) / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("original")
            before, count = docs.code_snapshot([workflow], {mapped, shared, local})
            self.assertEqual(count, 2)
            (Path(folder) / local).write_text("new private run")
            self.assertEqual(docs.code_snapshot([workflow], {mapped, shared, local})[0], before)
            (Path(folder) / mapped).write_text("changed KO contrast")
            after, _ = docs.code_snapshot([workflow], {mapped, shared, local})
            self.assertNotEqual(after["workflows"]["11"], before["workflows"]["11"])
            self.assertEqual(after["shared_directories"], before["shared_directories"])
            (Path(folder) / shared).write_text("changed colours")
            latest, _ = docs.code_snapshot([workflow], {mapped, shared, local})
            self.assertEqual(latest["workflows"], after["workflows"])
            self.assertNotEqual(latest["shared_directories"], after["shared_directories"])
            source = '{\n  "revision": "draft"\n}\n'
            generated = docs.render_snapshot(source, before)
            self.assertEqual(json.loads(docs.render_snapshot(generated, latest)),
                             {"revision": "draft", "code_snapshot": latest})

    def test_canon_checks_manifest_scope_and_bytes(self):
        spec = {"figures": {"S6": "C"}, "entries": [{"refs": ["FigS6C"], "producer": "19"}]}
        with tempfile.TemporaryDirectory() as folder, mock.patch.object(index, "ROOT", Path(folder)):
            root = Path(folder)
            asset_dir = root / index.CANON / "FigureS6"
            asset_dir.mkdir(parents=True)
            inventory = {f"{index.CANON}/panel_manifest.csv"}
            with (root / index.CANON / "panel_manifest.csv").open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(("reference", "format", "file", "sha256"))
                for fmt in ("pdf",):
                    relative = f"FigureS6/FigureS6C.{fmt}"
                    data = fmt.encode()
                    (root / index.CANON / relative).write_bytes(data)
                    inventory.add(f"{index.CANON}/{relative}")
                    writer.writerow(("FigS6C", fmt, relative, hashlib.sha256(data).hexdigest()))
            shelf = root / index.CANON / "README.md"
            row = "| [S6C](../current_panels.md#figs6c) | [PDF](FigureS6/FigureS6C.pdf) | [19](w) |"
            shelf.write_text(f"| Panel | Formats | Workflow |\n| --- | --- | --- |\n{row}\n")
            self.assertEqual(index.check_canonical_panels(spec, inventory)["canonical_panel_files"], 1)
            # A row left behind by a panel that has gone must stop the check.
            shelf.write_text(f"| Panel | Formats | Workflow |\n| --- | --- | --- |\n{row}\n"
                             "| [S6D](../current_panels.md#figs6d) | [PDF](FigureS6/FigureS6D.pdf) | [19](w) |\n")
            with self.assertRaisesRegex(AssertionError, "panel shelf README disagrees"):
                index.check_canonical_panels(spec, inventory)
            shelf.write_text(f"| Panel | Formats | Workflow |\n| --- | --- | --- |\n{row}\n")
            with self.assertRaisesRegex(AssertionError, "files missing from the manifest"):
                index.check_canonical_panels(spec, inventory | {f"{index.CANON}/stray.pdf"})
            # A panel deleted with its manifest row must still stop the check.
            gone = {"figures": {"S6": "CD"},
                    "entries": [{"refs": ["FigS6C"], "producer": "19"}, {"refs": ["FigS6D"], "producer": "19"}]}
            with self.assertRaisesRegex(AssertionError, "no canonical panel file"):
                index.check_canonical_panels(gone, inventory)
            page = "Figure1/Figure1_connectors.pdf"
            (root / index.CANON / "Figure1").mkdir()
            (root / index.CANON / page).write_bytes(b"lines")
            (root / index.CANON / index.CONNECTORS).write_text(
                f"file,sha256\n{page},{hashlib.sha256(b'lines').hexdigest()}\n")
            pages = {f"{index.CANON}/{index.CONNECTORS}", f"{index.CANON}/{page}"}
            self.assertEqual(index.check_canonical_panels(spec, inventory | pages)["canonical_panel_files"], 1)
            (root / index.CANON / page).write_bytes(b"other lines")
            with self.assertRaisesRegex(AssertionError, "Connector page checksum changed"):
                index.check_canonical_panels(spec, inventory | pages)
            (asset_dir / "FigureS6C.pdf").write_bytes(b"edited")
            with self.assertRaisesRegex(AssertionError, "checksum changed"):
                index.check_canonical_panels(spec, inventory)


if __name__ == "__main__":
    unittest.main()
