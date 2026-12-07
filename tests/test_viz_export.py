"""VZ-06 (MOLEQ-55, PRD FR-44, NFR-07): static slide figures carry their page's honest-framing note."""

import json

import pytest

pytest.importorskip("matplotlib")
pytest.importorskip("plotly")
pytest.importorskip("streamlit")

from viz.data import list_molecules, load_scan_data  # noqa: E402
from viz.export_figures import export_figures  # noqa: E402
from viz.framing import FRAMING_NOTE  # noqa: E402


@pytest.fixture(scope="module")
def exported(tmp_path_factory):
    out = tmp_path_factory.mktemp("cts_figures")
    return out, export_figures(out, dpi=50, html=False)


def _flat(text):
    return " ".join(text.split())


def test_every_molecule_is_exported_and_files_exist(exported):
    out, manifest = exported
    assert {e["molecule"] for e in manifest} == set(list_molecules(load_scan_data()))
    for entry in manifest:
        assert (out / entry["file"]).stat().st_size > 0, entry["file"]
    assert json.loads((out / "manifest.json").read_text(encoding="utf-8")) == manifest


def test_every_figure_carries_its_pages_honest_framing_text(exported):
    """NFR-07 acceptance: the note is drawn on the image, not left in the dashboard only."""
    _, manifest = exported
    for entry in manifest:
        assert FRAMING_NOTE in entry["notes"], entry["file"]
        for note in entry["notes"]:
            assert _flat(note) in entry["drawn_text"], (entry["file"], note[:60])


def test_accuracy_gap_figures_carry_the_comparison_report_note(exported):
    _, manifest = exported
    report = load_scan_data().comparison_report
    notes = {r["molecule"]: r["note"] for r in report.get("summary", []) if r.get("note")}
    gap = [e for e in manifest if e["view"] == "Accuracy gap"]
    assert gap, "no accuracy-gap figure was exported"
    for entry in gap:
        if entry["molecule"] in notes:
            assert any(notes[entry["molecule"]] in n for n in entry["notes"]), entry["file"]
