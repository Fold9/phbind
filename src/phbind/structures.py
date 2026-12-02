"""Normalize explicit chain groups without changing their geometry."""
from __future__ import annotations

import gzip
import io
import string
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser, MMCIFParser, PDBIO, MMCIFIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model
from Bio.PDB.Chain import Chain
from Bio.PDB.Residue import Residue
from Bio.PDB.Polypeptide import is_aa

TERMINAL_POLICY = "uncapped_linear_NH3_COO"
CAPS = {"ACE", "NME", "NMA", "NH2", "FOR"}

SIDECHAINS = {
    "ALA": "CB", "ARG": "CB CG CD NE CZ NH1 NH2", "ASN": "CB CG OD1 ND2",
    "ASP": "CB CG OD1 OD2", "CYS": "CB SG", "GLN": "CB CG CD OE1 NE2",
    "GLU": "CB CG CD OE1 OE2", "GLY": "", "HIS": "CB CG ND1 CD2 CE1 NE2",
    "ILE": "CB CG1 CG2 CD1", "LEU": "CB CG CD1 CD2", "LYS": "CB CG CD CE NZ",
    "MET": "CB CG SD CE", "PHE": "CB CG CD1 CD2 CE1 CE2 CZ", "PRO": "CB CG CD",
    "SER": "CB OG", "THR": "CB OG1 CG2", "TRP": "CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
    "TYR": "CB CG CD1 CD2 CE1 CE2 CZ OH", "VAL": "CB CG1 CG2",
}


def load(path, model=1):
    path = Path(path)
    text = gzip.open(path, "rt").read() if path.suffix == ".gz" else path.read_text()
    first = next((s.strip() for s in text.splitlines() if s.strip() and not s.lstrip().startswith("#")), "")
    cif = first.startswith("data_")
    if cif:
        data = MMCIF2Dict(io.StringIO(text))
        if "_atom_site.occupancy" not in data:
            data["_atom_site.occupancy"] = ["1.0"] * len(data["_atom_site.id"])
            writer = MMCIFIO(); writer.set_dict(data)
            stream = io.StringIO(); writer.save(stream); text = stream.getvalue()
    parser = MMCIFParser(QUIET=True) if cif else PDBParser(QUIET=True, PERMISSIVE=False)
    models = list(parser.get_structure("input", io.StringIO(text)))
    if model > len(models):
        raise ValueError(f"Model {model} missing in {path}")
    selected = models[model - 1]
    if cif:
        # HETATM is a record type, not evidence that a residue is nonpolymeric.
        count = len(data["_atom_site.id"])
        polymer_entities = set(data.get("_entity_poly.entity_id", []))
        polymer_keys = set()
        for i in range(count):
            seq = data.get("_atom_site.label_seq_id", ["."] * count)[i]
            entity = data.get("_atom_site.label_entity_id", ["."] * count)[i]
            serial = data.get("_atom_site.pdbx_PDB_model_num", ["1"] * count)[i]
            if "_atom_site.pdbx_PDB_model_num" in data and str(selected.serial_num) != serial:
                continue
            if seq not in (".", "?") or entity in polymer_entities:
                chain = data.get("_atom_site.auth_asym_id", data["_atom_site.label_asym_id"])[i]
                number = data.get("_atom_site.auth_seq_id", data["_atom_site.label_seq_id"])[i]
                icode = data.get("_atom_site.pdbx_PDB_ins_code", ["?"] * count)[i]
                polymer_keys.add((chain, int(number), " " if icode in ("?", ".") else icode))
        for chain in selected:
            for residue in chain:
                residue.xtra["polymer"] = (chain.id, residue.id[1], residue.id[2]) in polymer_keys
    else:
        # Biopython does not retain TER boundaries within a reused chain ID.
        active, ordinal, last_chain, ended = 1, 0, None, set()
        for line in text.splitlines():
            tag = line[:6].strip()
            if tag == "MODEL":
                ordinal += 1
                active, last_chain, ended = ordinal, None, set()
            if active != model:
                continue
            if tag == "TER" and last_chain is not None:
                ended.add(last_chain)
            elif tag == "ATOM":
                last_chain = line[21]
                if last_chain in ended:
                    raise ValueError(f"Multiple peptide segments in chain {last_chain}; assign separate chain IDs")
    return selected


def protein_chains(model):
    return {c.id for c in model if any(r.id[0] == " " or is_aa(r, standard=False)
                                     or r.xtra.get("polymer") for r in c)}


def normalize(model, source_map, canonical, expected=None):
    for source in model:
        for residue in source:
            if residue.id[0] != " " and (is_aa(residue, standard=False)
                    or residue.xtra.get("polymer") or residue.resname in CAPS
                    or {"N", "CA", "C", "O"} <= {a.name for a in residue}):
                raise ValueError(f"Unsupported polymer residue or cap {source.id}:{residue.id} "
                                 f"({residue.resname}); supply uncapped standard amino acids")
    selected = set(source_map.values())
    if protein_chains(model) != selected:
        raise ValueError(f"Assign every protein chain explicitly: file={sorted(protein_chains(model))}, selected={sorted(selected)}")
    structure = Structure("normalized"); output = Model(0); structure.add(output)
    mapping, sequences = [], {}
    for complex_id in canonical:
        if complex_id not in source_map:
            continue
        source_id = source_map[complex_id]
        if source_id not in model:
            raise ValueError(f"Missing chain {source_id}")
        chain = Chain(canonical[complex_id]); output.add(chain)
        residues = [r for r in model[source_id] if r.id[0] == " "]
        names = [r.resname for r in residues]
        if not names or len(names) > 9999:
            raise ValueError("Each chain needs 1–9999 residues")
        if expected is not None and names != expected[complex_id]:
            raise ValueError(f"Independent chain {source_id} sequence does not exactly match complex chain {complex_id}")
        sequences[complex_id] = names
        for index, residue in enumerate(residues, 1):
            if residue.resname not in SIDECHAINS or residue.is_disordered():
                raise ValueError(f"Unsupported or disordered residue {source_id}:{residue.id}; supply standard resolved amino acids")
            required = set(("N CA C O " + SIDECHAINS[residue.resname]).split())
            missing = required - {a.name for a in residue}
            if missing:
                raise ValueError(f"Missing heavy atoms at {source_id}:{residue.id}: {sorted(missing)}")
            if index == len(residues) and "OXT" not in residue:
                raise ValueError(f"Missing terminal OXT at {source_id}:{residue.id}; "
                                 "only uncapped linear chains with explicit terminal chemistry are supported")
            if index < len(residues) and "OXT" in residue:
                raise ValueError(f"Internal OXT at {source_id}:{residue.id}; possible peptide-chain break")
            if index > 1:
                previous = residues[index - 2]
                distance = float(np.linalg.norm(previous["C"].coord - residue["N"].coord))
                if not 1.0 <= distance <= 1.8:
                    raise ValueError(f"Invalid peptide C-N distance {distance:.3f} A between "
                                     f"{source_id}:{previous.id} and {source_id}:{residue.id}; possible chain break")
            new = Residue((" ", index, " "), residue.resname, " ")
            chain.add(new)
            for atom in residue:
                if atom.element in ("H", "D"):
                    continue
                if not np.isfinite(atom.coord).all():
                    raise ValueError("Nonfinite atom coordinates")
                clone = atom.copy(); clone.set_altloc(" "); new.add(clone)
            mapping.append(dict(complex_chain=complex_id, source_chain=source_id,
                                source_residue_number=residue.id[1], source_insertion_code=residue.id[2].strip(),
                                chain=chain.id, residue=index, resname=residue.resname))
    return structure, mapping, sequences


def write(structure, path, chains=None):
    from Bio.PDB import Select
    class Selected(Select):
        def accept_chain(self, chain):
            return chains is None or chain.id in chains
    writer = PDBIO(); writer.set_structure(structure); writer.save(str(path), Selected())


def disulfides(structure):
    sites = [(c.id, r.id[1], r["SG"].coord) for c in structure[0] for r in c if r.resname == "CYS"]
    pairs = set()
    for i, (chain, index, xyz) in enumerate(sites):
        for ch, ix, other in sites[i+1:]:
            if np.linalg.norm(xyz-other) <= 2.5:
                pairs.add(tuple(sorted(((chain, index), (ch, ix)))))
    occupied = [site for pair in pairs for site in pair]
    if len(set(occupied)) != len(occupied):
        raise ValueError("Ambiguous disulfide geometry: one cysteine has multiple partners")
    return pairs


def prepare(config, folder):
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True)
    chains = config["target_chains"] + config["binder_chains"]
    complex_model = load(config["complex"], config["model"])
    # Preserve the input chain/atom traversal order: PROPKA's iterative coupled
    # group treatment can show small order-dependent changes.
    ordered = [c.id for c in complex_model if c.id in chains]
    canonical = dict(zip(ordered, string.ascii_uppercase + string.ascii_lowercase + string.digits))
    complex_s, mapping, sequences = normalize(complex_model, {c:c for c in chains}, canonical)
    target = [canonical[c] for c in config["target_chains"]]
    binder = [canonical[c] for c in config["binder_chains"]]
    pairs = disulfides(complex_s)
    if any((a[0] in target) != (b[0] in target) for a, b in pairs):
        raise ValueError("Covalent disulfide joins target and binder; a noncovalent binding cycle is undefined")
    states = {"complex": str(folder / "complex.pdb")}
    write(complex_s, states["complex"])
    warnings = ["Protein heavy atoms only: waters, glycans, ligands and input hydrogens are omitted."]
    maps = {"complex": mapping}
    for mode in config["free_states"]:
        for role, selected in (("target", target), ("binder", binder)):
            name = f"{mode}_{role}"; states[name] = str(folder / f"{name}.pdb")
            if mode == "deletion":
                write(complex_s, states[name], selected)
                maps[name] = [r for r in mapping if r["chain"] in selected]
            else:
                spec = config["independent"][role]
                state, maps[name], _ = normalize(load(spec["path"], spec["model"]), spec["chain_map"], canonical, sequences)
                reference = {p for p in pairs if p[0][0] in selected}
                if disulfides(state) != reference:
                    raise ValueError(f"Independent {role} disulfide topology differs from complex; check structures before comparing pKa states")
                write(state, states[name])
    return dict(states=states, chain_map=canonical, target_chains=target, binder_chains=binder,
                residue_maps=maps, sequences=sequences, warnings=warnings,
                terminal_policy=TERMINAL_POLICY,
                disulfide_pairs=[[list(a), list(b)] for a, b in sorted(pairs)],
                excluded_cystines=[list(s) for s in sorted({s for p in pairs for s in p})])
