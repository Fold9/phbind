"""PROPKA 3.5 wrapper for predicting per-site pKa values from PDB structures."""
from __future__ import annotations

import contextlib
import io
from pathlib import Path


def predict_pka(pdb_path: str | Path) -> list[dict]:
    """Run PROPKA on a single PDB file and return its titratable sites."""
    from propka.run import single

    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        molecule = single(str(pdb_path), write_pka=False, optargs=["-d", "-q"])
    raw = molecule.conformations[molecule.conformation_names[0]]
    coupling = {g.label: [h.label for h in g.non_covalently_coupled_groups] for g in raw.groups}
    # PROPKA's C-terminal group has type COO (same as Asp/Glu); retain its terminal marker.
    return [
        dict(
            chain=g.atom.chain_id,
            residue=int(g.atom.res_num),
            group=g.atom.terminal or g.type,
            pka=float(g.pka_value),
            coupled=coupling.get(g.label, []),
            buried=float(g.buried),
        )
        for g in molecule.conformations["AVR"].groups
        if g.titratable
    ]
