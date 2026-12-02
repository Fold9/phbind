"""PROPKA titrating-site inventory validation."""
from __future__ import annotations

from .thermodynamics import keyed

PROPKA_GROUPS = {
    "ASP": "COO",
    "GLU": "COO",
    "HIS": "HIS",
    "LYS": "LYS",
    "ARG": "ARG",
    "CYS": "CYS",
    "TYR": "TYR",
}


def expected_sites(residue_map, excluded=()):
    excluded = set(map(tuple, excluded))
    expected, chains = set(), {}
    for row in residue_map:
        chain, residue, name = row["chain"], row["residue"], row["resname"]
        chains.setdefault(chain, []).append(residue)
        if name in PROPKA_GROUPS and not (name == "CYS" and (chain, residue) in excluded):
            expected.add((chain, residue, PROPKA_GROUPS[name]))
    for chain, residues in chains.items():
        expected.update(((chain, min(residues), "N+"), (chain, max(residues), "C-")))
    return expected


def validate_inventory(states, prepared):
    """Ensure PROPKA reported the exact expected titrating sites for every state."""
    excluded = set(map(tuple, prepared["excluded_cystines"]))
    if set(states) != set(prepared["states"]):
        raise ValueError("PROPKA structural-state inventory mismatch")
    for state, rows in states.items():
        actual = set(keyed(rows))
        actual = {key for key in actual if not (key[2] == "CYS" and key[:2] in excluded)}
        expected = expected_sites(prepared["residue_maps"][state], excluded)
        if actual != expected:
            raise ValueError(
                f"PROPKA expected-site inventory mismatch in {state}: "
                f"missing={sorted(expected - actual)}, unexpected={sorted(actual - expected)}"
            )
