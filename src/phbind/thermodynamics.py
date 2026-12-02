"""Independent-site binding polynomials and proton-linked selectivity."""
from __future__ import annotations

import math
import numpy as np

TERMINI = {"N+", "C-"}


def log_q(pkas, ph: float) -> float:
    """Return log10 of the independent-site protonation partition function."""
    return float(np.logaddexp(0.0, (np.asarray(pkas, dtype=float) - ph) * np.log(10.0)).sum() / np.log(10.0))


def fraction(pka: float, ph: float) -> float:
    """Return equilibrium protonation probability for a single site at a given pH."""
    return float(np.exp(-np.logaddexp(0.0, (ph - pka) * np.log(10.0))))


def selectivity(bound, free, low: float, high: float) -> float:
    """Return the acid-on log10 linkage score S = log10[Kd(pH_high) / Kd(pH_low)]."""
    b, f = np.asarray(bound, dtype=float), np.asarray(free, dtype=float)
    if b.shape != f.shape or b.ndim != 1 or not np.isfinite(b).all() or not np.isfinite(f).all():
        raise ValueError("Finite matched one-dimensional pKa arrays required")
    if not math.isfinite(low) or not math.isfinite(high) or low >= high:
        raise ValueError("Require finite low < high")
    return log_q(b, low) - log_q(f, low) - log_q(b, high) + log_q(f, high)


def keyed(sites):
    result = {}
    for site in sites:
        key = (site["chain"], int(site["residue"]), site["group"])
        if key in result:
            raise ValueError(f"Duplicate titrating site: {key}")
        result[key] = site
    return result


def pair_sites(bound, target, binder, excluded):
    """Match titrating sites between bound complex and unbound partners."""
    def clean(sites):
        return [s for s in sites if not (s["group"] == "CYS" and (s["chain"], int(s["residue"])) in excluded)]

    b, t, l = (keyed(clean(s)) for s in (bound, target, binder))
    if t.keys() & l.keys():
        raise ValueError("Free partners have overlapping site identifiers")
    f = {**t, **l}
    if b.keys() != f.keys():
        raise ValueError(f"Bound/free titrating-site inventory mismatch: {sorted(b.keys() ^ f.keys())}")
    return b, f


def score_fields(score: float, scope: str) -> dict:
    result = dict(signed_score=score, score_scope=scope, units="log10_linkage")
    if scope == "full_proton_linkage":
        result.update(
            signed_log10_kd_high_over_low=score,
            kd_high_over_low=10.0 ** score if -300 < score < 300 else None,
        )
    return result


def summarize(rows, include_termini: bool) -> dict:
    nonterminal = sum(r["log10_contribution"] for r in rows if r["group"] not in TERMINI)
    full = sum(r["log10_contribution"] for r in rows)
    score = full if include_termini else nonterminal
    scope = "full_proton_linkage" if include_termini else "nonterminal_linkage_contribution"
    return {
        **score_fields(score, scope),
        "nonterminal_log10_contribution": nonterminal,
        "all_reported_sites_log10_contribution": full,
        "terminal_log10_contribution": full - nonterminal,
        "full_log10_kd_high_over_low": full,
        "per_site": rows,
    }


def pka_cycle(bound, target, binder, low: float, high: float, include_termini: bool = False, excluded=()) -> dict:
    """Compute per-site and total pH selectivity from bound and free pKa lists."""
    b, f = pair_sites(bound, target, binder, set(map(tuple, excluded)))
    rows = []
    for key in sorted(b):
        bp, fp = b[key]["pka"], f[key]["pka"]
        row = dict(
            chain=key[0],
            residue=key[1],
            group=key[2],
            bound_pka=bp,
            free_pka=fp,
            delta_pka=bp - fp,
            log10_contribution=selectivity([bp], [fp], low, high),
            uptake_low=fraction(bp, low) - fraction(fp, low),
            uptake_high=fraction(bp, high) - fraction(fp, high),
        )
        for field in ("coupled", "buried"):
            for label, data in (("bound", b[key]), ("free", f[key])):
                if field in data:
                    row[f"{label}_{field}"] = data[field]
        rows.append(row)
    result = summarize(rows, include_termini)
    selected = [r for r in rows if include_termini or r["group"] not in TERMINI]
    result.update(
        proton_uptake_low=sum(r["uptake_low"] for r in selected),
        proton_uptake_high=sum(r["uptake_high"] for r in selected),
    )
    return result
