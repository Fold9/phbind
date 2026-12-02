"""High-level PROPKA partner-deletion pH-selectivity scoring API."""
from __future__ import annotations

import csv
import json
import math
import tempfile
from pathlib import Path

from .inventory import validate_inventory
from .propka import predict_pka
from .structures import prepare
from .thermodynamics import pka_cycle


def _validate_inputs(
    complex_path: str | Path,
    target_chains: list[str],
    binder_chains: list[str],
    ph_low: float,
    ph_high: float,
    objective: str,
    model: int,
) -> dict:
    if not target_chains or not binder_chains:
        raise ValueError("Both target_chains and binder_chains must be nonempty")
    if len(set(target_chains)) != len(target_chains) or len(set(binder_chains)) != len(binder_chains):
        raise ValueError("Duplicate chain IDs in target_chains or binder_chains")
    if set(target_chains) & set(binder_chains):
        raise ValueError("target_chains and binder_chains must be disjoint")
    if not (math.isfinite(ph_low) and math.isfinite(ph_high) and 0.0 <= ph_low < ph_high <= 14.0):
        raise ValueError("Require 0 <= ph_low < ph_high <= 14")
    if objective not in ("acid_on", "acid_off"):
        raise ValueError("objective must be 'acid_on' or 'acid_off'")
    if type(model) is not int or model < 1:
        raise ValueError("model must be a positive 1-based integer")
    return {
        "complex": str(Path(complex_path).expanduser().resolve()),
        "target_chains": list(target_chains),
        "binder_chains": list(binder_chains),
        "ph_low": float(ph_low),
        "ph_high": float(ph_high),
        "objective": objective,
        "free_states": ["deletion"],
        "model": model,
    }


def _write_sites_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {k: json.dumps(v) if isinstance(v, (dict, list)) else v for k, v in row.items()}
            )


def score_complex(
    complex_path: str | Path,
    target_chains: list[str],
    binder_chains: list[str],
    ph_low: float = 6.5,
    ph_high: float = 7.4,
    objective: str = "acid_on",
    include_termini: bool = False,
    model: int = 1,
    out_dir: str | Path | None = None,
) -> dict:
    """Compute the PROPKA partner-deletion pH-selectivity score S for a complex structure.

    Parameters
    ----------
    complex_path : str or Path
        Path to the bound complex structure (`.pdb`, `.cif`, `.pdb.gz`, or `.cif.gz`).
    target_chains : list[str]
        Chain IDs belonging to the target protein.
    binder_chains : list[str]
        Chain IDs belonging to the binder protein.
    ph_low : float
        Lower (acidic) pH of the operating window (default: 6.5).
    ph_high : float
        Upper (physiological) pH of the operating window (default: 7.4).
    objective : {"acid_on", "acid_off"}
        Direction of desired selectivity. `signed_score` is always S = log10[Kd(pH_high)/Kd(pH_low)];
        `objective_score` is +S for acid_on and -S for acid_off.
    include_termini : bool
        Whether to include N- and C-terminal titrating groups in `signed_score` (default: False).
    model : int
        1-based model index for multi-model structure files (default: 1).
    out_dir : str or Path, optional
        If provided, writes `results.json`, `sites.csv`, and prepared PDBs into this directory.
    """
    config = _validate_inputs(complex_path, target_chains, binder_chains, ph_low, ph_high, objective, model)

    def _run_in(workdir: Path) -> dict:
        prepared = prepare(config, workdir / "structures")
        states = {name: predict_pka(path) for name, path in prepared["states"].items()}
        validate_inventory(states, prepared)
        cycle = pka_cycle(
            states["complex"],
            states["deletion_target"],
            states["deletion_binder"],
            low=config["ph_low"],
            high=config["ph_high"],
            include_termini=include_termini,
            excluded=prepared["excluded_cystines"],
        )
        signed = cycle["signed_score"]
        cycle["objective_score"] = signed if objective == "acid_on" else -signed
        result = {
            "complex": config["complex"],
            "target_chains": config["target_chains"],
            "binder_chains": config["binder_chains"],
            "ph_low": config["ph_low"],
            "ph_high": config["ph_high"],
            "objective": objective,
            "include_termini": include_termini,
            "signed_score": signed,
            "objective_score": cycle["objective_score"],
            "units": cycle["units"],
            "score_scope": cycle["score_scope"],
            "proton_uptake_low": cycle["proton_uptake_low"],
            "proton_uptake_high": cycle["proton_uptake_high"],
            "nonterminal_log10_contribution": cycle["nonterminal_log10_contribution"],
            "terminal_log10_contribution": cycle["terminal_log10_contribution"],
            "full_log10_kd_high_over_low": cycle["full_log10_kd_high_over_low"],
            "chain_map": prepared["chain_map"],
            "disulfide_pairs": prepared["disulfide_pairs"],
            "per_site": cycle["per_site"],
        }
        return result

    if out_dir is not None:
        out_path = Path(out_dir).expanduser().resolve()
        out_path.mkdir(parents=True, exist_ok=True)
        result = _run_in(out_path)
        (out_path / "results.json").write_text(json.dumps(result, indent=2) + "\n")
        _write_sites_csv(out_path / "sites.csv", result["per_site"])
        return result

    with tempfile.TemporaryDirectory(prefix="phbind_") as tmp:
        return _run_in(Path(tmp))


def score_from_config(config_path: str | Path, out_dir: str | Path | None = None) -> dict:
    """Load a JSON config file and run `score_complex`."""
    path = Path(config_path).expanduser().resolve()
    data = json.loads(path.read_text())
    complex_path = (path.parent / Path(data["complex"]).expanduser()).resolve()
    return score_complex(
        complex_path=complex_path,
        target_chains=data["target_chains"],
        binder_chains=data["binder_chains"],
        ph_low=data.get("ph_low", 6.5),
        ph_high=data.get("ph_high", 7.4),
        objective=data.get("objective", "acid_on"),
        include_termini=data.get("include_termini", False),
        model=data.get("model", 1),
        out_dir=out_dir,
    )
