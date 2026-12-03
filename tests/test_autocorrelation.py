import json
from pathlib import Path
import numpy as np

from pymacs_autocorrelation import DEFAULTS, normalized_acf, resolve_settings, run_autocorrelation
from pymacs_run import analysis_command


def test_defaults_and_saved_precedence():
    assert resolve_settings(saved={}) == DEFAULTS
    assert resolve_settings(saved={"acf_max_lag_ns": 12})["acf_max_lag_ns"] == 12
    assert resolve_settings(saved={"autocorrelation": False})["autocorrelation"] is False


def test_constant_and_short_acf_are_safe():
    assert normalized_acf([2, 2, 2])[1:] == (0.0, 3.0)
    assert normalized_acf([1])[0].tolist() == [1.0]


def test_output_contract_and_cache(tmp_path):
    root = tmp_path / "Analysis_Results"; root.mkdir()
    (root / "Protein_RMSD.csv").write_text("Time_ns,RMSD\n0,1\n1,2\n2,1\n3,2\n")
    manifest = run_autocorrelation(root)
    target = root / "Autocorrelation"
    assert manifest["resolved_settings"]["acf_mode"] == "comprehensive"
    for name in ("autocorrelation_manifest.json", "run_manifest.json", "autocorrelation_summary.csv", "effective_sample_size.csv", "convergence_by_window.csv", "feature_timeseries.csv.gz"):
        assert (target / name).exists()
    assert json.loads((target / "autocorrelation_manifest.json").read_text())["features"]
    assert run_autocorrelation(root) == manifest


def test_submission_forwards_default_acf():
    config = {"simulation": {"mode": "protein"}, "setup": {}, "analysis": {}}
    command = analysis_command(config)
    assert "--autocorrelation" in command and "--acf-mode" in command


def test_figurebook_caption_catalogue_is_retained():
    root = Path(__file__).resolve().parents[1]
    captions = (root / "4_MDfigs.txt").read_text()
    assert "PROTAC MD ANALYSIS — FULL FIGURE CAPTION SET" in captions
    assert "Protein_RMSD.png" in captions
    assert "Figure F1. Dynamics, Autocorrelation & Convergence Ranking" in captions


def test_pdf_has_manifest_path_resolver():
    source = (Path(__file__).resolve().parents[1] / "4PDF4MD.py").read_text()
    assert "def resolve_step_f_figure" in source
    assert "manifest_path.parent.parent / candidate" in source
