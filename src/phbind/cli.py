"""Command-line interface for PROPKA pH-selectivity scoring."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import __version__
from .scoring import score_complex, score_from_config


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        prog="phbind",
        description="Compute PROPKA partner-deletion pH-selectivity scores for protein complexes.",
    )
    parser.add_argument("--version", action="version", version=__version__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    score_p = subparsers.add_parser("score", help="Score a single bound complex structure")
    score_p.add_argument("structure", type=Path, help="Complex structure (.pdb, .cif, .pdb.gz, or .cif.gz)")
    score_p.add_argument("--target-chains", nargs="+", required=True, help="Target chain ID(s)")
    score_p.add_argument("--binder-chains", nargs="+", required=True, help="Binder chain ID(s)")
    score_p.add_argument("--ph-low", type=float, default=6.5, help="Acidic pH (default: 6.5)")
    score_p.add_argument("--ph-high", type=float, default=7.4, help="Physiological pH (default: 7.4)")
    score_p.add_argument("--objective", choices=["acid_on", "acid_off"], default="acid_on")
    score_p.add_argument("--include-termini", action="store_true", help="Include N- and C-terminal groups")
    score_p.add_argument("--model", type=int, default=1, help="1-based model index (default: 1)")
    score_p.add_argument("--out", type=Path, default=None, help="Optional output directory for results.json and sites.csv")

    cfg_p = subparsers.add_parser("score-config", help="Score a complex defined by a JSON config file")
    cfg_p.add_argument("config", type=Path, help="Path to JSON config")
    cfg_p.add_argument("--out", type=Path, default=None, help="Optional output directory for results.json and sites.csv")

    try:
        args = parser.parse_args(argv)
        if args.command == "score":
            result = score_complex(
                complex_path=args.structure,
                target_chains=args.target_chains,
                binder_chains=args.binder_chains,
                ph_low=args.ph_low,
                ph_high=args.ph_high,
                objective=args.objective,
                include_termini=args.include_termini,
                model=args.model,
                out_dir=args.out,
            )
        else:
            result = score_from_config(args.config, out_dir=args.out)

        summary = {
            k: result[k]
            for k in (
                "signed_score",
                "objective_score",
                "objective",
                "ph_low",
                "ph_high",
                "units",
                "score_scope",
                "proton_uptake_low",
                "proton_uptake_high",
            )
        }
        print(json.dumps(summary, indent=2))
        if args.out is not None:
            print(f"Wrote detailed results to {args.out / 'results.json'}", file=sys.stderr)
        return 0
    except (ValueError, OSError, KeyError) as exc:
        print(f"phbind: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
