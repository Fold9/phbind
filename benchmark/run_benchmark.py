#!/usr/bin/env python3
"""Reproduce Table 1 from the blog post using PROPKA partner-deletion scoring."""
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import time

import numpy as np

from phbind import score_complex


def _average_ranks(values: np.ndarray) -> np.ndarray:
    """Compute average ranks (1-based) with exact tie handling."""
    order = np.argsort(values, kind="mergesort")
    sorted_vals = values[order]
    ranks = np.empty(len(values), dtype=float)
    i = 0
    while i < len(sorted_vals):
        j = i + 1
        while j < len(sorted_vals) and sorted_vals[j] == sorted_vals[i]:
            j += 1
        avg_rank = 0.5 * (i + j - 1) + 1.0
        ranks[order[i:j]] = avg_rank
        i = j
    return ranks


def spearman_rho(x: list[float], y: list[float]) -> float:
    """Compute tie-aware Spearman rank correlation without requiring SciPy."""
    rx = _average_ranks(np.asarray(x, dtype=float))
    ry = _average_ranks(np.asarray(y, dtype=float))
    rx -= rx.mean()
    ry -= ry.mean()
    denom = float(np.sqrt(np.dot(rx, rx) * np.dot(ry, ry)))
    return float(np.dot(rx, ry) / denom) if denom > 0 else float("nan")


def _score_row(args: tuple[dict, Path]) -> dict:
    row, bench_dir = args
    result = score_complex(
        complex_path=bench_dir / row["structure_file"],
        target_chains=row["target_chains"].split(","),
        binder_chains=row["binder_chains"].split(","),
        ph_low=float(row["ph_low"]),
        ph_high=float(row["ph_high"]),
        objective="acid_on",
        include_termini=False,
    )
    score = result["signed_score"]
    ref = float(row["reference_propka_score"])
    return {
        **row,
        "computed_propka_score": score,
        "abs_diff_vs_reference": abs(score - ref),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Reproduce Table 1 PROPKA benchmark.")
    parser.add_argument(
        "--dataset",
        type=Path,
        default=Path(__file__).resolve().parent / "dataset.csv",
        help="Path to benchmark dataset.csv",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path(__file__).resolve().parent / "results",
        help="Directory for per_case_scores.csv and table1_summary.csv",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=4,
        help="Number of parallel worker processes (default: 4)",
    )
    args = parser.parse_args()

    bench_dir = args.dataset.resolve().parent
    with args.dataset.open(newline="") as f:
        rows = list(csv.DictReader(f))

    started = time.monotonic()
    if args.workers > 1:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            scored = list(pool.map(_score_row, [(r, bench_dir) for r in rows]))
    else:
        scored = [_score_row((r, bench_dir)) for r in rows]
    elapsed = time.monotonic() - started

    args.out_dir.mkdir(parents=True, exist_ok=True)
    per_case_path = args.out_dir / "per_case_scores.csv"
    with per_case_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(scored[0].keys()))
        writer.writeheader()
        writer.writerows(scored)

    # Group by panel preserving dataset order
    panels: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    for r in scored:
        ph_win = f"{float(r['ph_low']):.1f} / {float(r['ph_high']):.1f}"
        panels[(r["target"], r["panel"], ph_win)].append(r)

    summary_rows = []
    for (target, panel, ph_win), items in panels.items():
        exp = [float(x["experimental_log10_kd_ratio"]) for x in items]
        pred = [float(x["computed_propka_score"]) for x in items]
        rho = spearman_rho(pred, exp)
        summary_rows.append(
            {
                "target": target,
                "panel": panel,
                "ph_window": ph_win,
                "n": len(items),
                "spearman_rho": rho,
            }
        )

    total_n = sum(r["n"] for r in summary_rows)
    mean_rho = float(np.mean([r["spearman_rho"] for r in summary_rows]))
    weighted_rho = float(sum(r["n"] * r["spearman_rho"] for r in summary_rows) / total_n)
    max_diff = max(r["abs_diff_vs_reference"] for r in scored)

    summary_path = args.out_dir / "table1_summary.csv"
    with summary_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["target", "panel", "ph_window", "n", "spearman_rho"])
        writer.writeheader()
        writer.writerows(summary_rows)
        writer.writerow({"target": "", "panel": "Mean across panels", "ph_window": "", "n": total_n, "spearman_rho": mean_rho})
        writer.writerow({"target": "", "panel": "n-weighted mean", "ph_window": "", "n": total_n, "spearman_rho": weighted_rho})

    print(f"\nScored {len(scored)} cases across {len(summary_rows)} panels in {elapsed:.1f}s (max |diff| vs reference = {max_diff:.2e})\n")
    print(f"| {'Target':<6} | {'Panel':<37} | {'pH window':<9} | {'n':>2} | {'Best-PAE rho':>12} |")
    print(f"|{'-'*8}|{'-'*39}|{'-'*11}|{'-'*4}|{'-'*14}|")
    for r in summary_rows:
        print(f"| {r['target']:<6} | {r['panel']:<37} | {r['ph_window']:<9} | {r['n']:>2} | {r['spearman_rho']:>+12.3f} |")
    print(f"|{'-'*8}|{'-'*39}|{'-'*11}|{'-'*4}|{'-'*14}|")
    print(f"| {'':<6} | {'Mean across panels':<37} | {'':<9} | {total_n:>2} | {mean_rho:>+12.3f} |")
    print(f"| {'':<6} | {'n-weighted mean':<37} | {'':<9} | {total_n:>2} | {weighted_rho:>+12.3f} |")
    print(f"\nSaved:\n  {per_case_path}\n  {summary_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
