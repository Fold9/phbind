"""Unit and integration tests for PROPKA pH-selectivity scoring."""
from __future__ import annotations

import math
from pathlib import Path

import pytest

from phbind import fraction, pka_cycle, score_complex, selectivity
from phbind.cli import main as cli_main


def test_worked_single_site_example():
    """Verify the worked single-site example in Appendix A of the blog post."""
    score = selectivity([7.5], [6.0], low=6.5, high=7.4)
    assert math.isclose(score, 0.5851, abs_tol=1e-4)
    assert math.isclose(10.0 ** score, 3.8469, abs_tol=1e-3)


def test_histidine_titration_fractions():
    """Verify histidine reference pKa=6.5 protonation probabilities at pH 7.4 and 6.5."""
    assert math.isclose(fraction(6.5, 6.5), 0.5, abs_tol=1e-12)
    assert math.isclose(fraction(6.5, 7.4), 0.1118, abs_tol=1e-3)


def test_far_outside_window_sites_cancel():
    """Sites always protonated or always deprotonated contribute ~0."""
    always_deprot = selectivity([2.0], [1.0], low=6.5, high=7.4)
    always_prot = selectivity([12.0], [11.0], low=6.5, high=7.4)
    assert abs(always_deprot) < 1e-4
    assert abs(always_prot) < 1e-4


def test_pka_cycle_termini_and_disulfide_exclusion():
    bound = [
        {"chain": "A", "residue": 1, "group": "N+", "pka": 8.2},
        {"chain": "A", "residue": 10, "group": "HIS", "pka": 7.5},
        {"chain": "A", "residue": 20, "group": "CYS", "pka": 9.0},
        {"chain": "B", "residue": 1, "group": "N+", "pka": 7.8},
    ]
    target = [
        {"chain": "A", "residue": 1, "group": "N+", "pka": 7.5},
        {"chain": "A", "residue": 10, "group": "HIS", "pka": 6.0},
        {"chain": "A", "residue": 20, "group": "CYS", "pka": 8.0},
    ]
    binder = [
        {"chain": "B", "residue": 1, "group": "N+", "pka": 7.8},
    ]
    res_no_term = pka_cycle(
        bound, target, binder, low=6.5, high=7.4, include_termini=False, excluded=[("A", 20)]
    )
    assert math.isclose(res_no_term["signed_score"], selectivity([7.5], [6.0], 6.5, 7.4), abs_tol=1e-12)
    res_with_term = pka_cycle(
        bound, target, binder, low=6.5, high=7.4, include_termini=True, excluded=[("A", 20)]
    )
    assert res_with_term["signed_score"] > res_no_term["signed_score"]


def test_end_to_end_scoring_and_cli(tmp_path):
    """Score one bundled benchmark structure via Python API and CLI."""
    repo_root = Path(__file__).resolve().parents[1]
    sample_pdb = repo_root / "benchmark" / "structures" / "complex_1c0bdd9f96260906_s7.pdb.gz"
    if not sample_pdb.exists():
        pytest.skip("Benchmark structures not present")

    out_dir = tmp_path / "out"
    res = score_complex(
        sample_pdb,
        target_chains=["A"],
        binder_chains=["B", "C"],
        ph_low=5.0,
        ph_high=7.4,
        objective="acid_on",
        out_dir=out_dir,
    )
    assert math.isfinite(res["signed_score"])
    assert math.isclose(res["signed_score"], 0.23167920397477887, abs_tol=1e-6)
    assert (out_dir / "results.json").exists()
    assert (out_dir / "sites.csv").exists()

    rc = cli_main([
        "score",
        str(sample_pdb),
        "--target-chains", "A",
        "--binder-chains", "B", "C",
        "--ph-low", "5.0",
        "--ph-high", "7.4",
    ])
    assert rc == 0
