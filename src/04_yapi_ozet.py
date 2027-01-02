from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
import json
import math
import warnings

from Bio.PDB import PDBParser, MMCIFParser
from Bio.SeqUtils import seq1


# ============================================================
# 1. PROJECT PATHS AND STRUCTURE SETTINGS
# ============================================================

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
REPORTS = ROOT / "results" / "reports"
FIGURES = ROOT / "results" / "figures"

PDB_7K7R = RAW / "7K7R.pdb"
# Prefer mmCIF for 7UQC because it preserves label/auth chain metadata
# and modified-residue annotations more reliably than legacy PDB.
CIF_7UQC = RAW / "7UQC.cif"
PDB_7UQC_FALLBACK = RAW / "7UQC.pdb"

OUTPUT_JSON = REPORTS / "yapi_ozet.json"
OUTPUT_TXT = REPORTS / "yapi_ozet.txt"

# Map standard and modified residues to their parent amino-acid letters.
THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D",
    "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
    "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
    "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "SEP": "S", "TPO": "T", "PTR": "Y",
}

HEAVY_ATOM_ELEMENTS = {"C", "N", "O", "S", "P"}
ARG_DONOR_ATOMS = {"NE", "NH1", "NH2"}
PHOSPHATE_OXYGEN_ATOMS = {
    "O1P", "O2P", "O3P", "OP1", "OP2", "OP3"
}


# ============================================================
# 2. SAFE OUTPUT DIRECTORY CREATION
# ============================================================

def ensure_directory(path: Path) -> None:
    if path.exists() and not path.is_dir():
        raise NotADirectoryError(f"This path is not a directory: {path}")
    path.mkdir(parents=True, exist_ok=True)


def residue_number(residue) -> int:
    return int(residue.id[1])


def amino_acid_residues(chain):
    """Return coordinate-modelled amino-acid residues, including SEP."""
    selected = []
    for residue in chain.get_residues():
        if residue.resname in THREE_TO_ONE:
            selected.append(residue)
    return selected


def chain_sequence(chain) -> str:
    return "".join(
        THREE_TO_ONE[res.resname]
        for res in amino_acid_residues(chain)
    )


def residue_by_number(chain, number: int):
    matches = [
        res for res in amino_acid_residues(chain)
        if residue_number(res) == number
    ]
    return matches[0] if matches else None


def heavy_atoms(residue):
    atoms = []
    for atom in residue.get_atoms():
        element = (getattr(atom, "element", "") or "").strip().upper()
        if element in HEAVY_ATOM_ELEMENTS:
            atoms.append(atom)
    return atoms


def min_atom_distance(atom_group_a, atom_group_b):
    best = None
    for atom_a in atom_group_a:
        for atom_b in atom_group_b:
            distance = float(atom_a - atom_b)
            if best is None or distance < best["distance_angstrom"]:
                best = {
                    "distance_angstrom": distance,
                    "atom_a": atom_a.get_name().strip(),
                    "atom_b": atom_b.get_name().strip(),
                }
    return best


def arginine_sidechain_atoms(residue):
    return [
        atom for atom in residue.get_atoms()
        if atom.get_name().strip() in ARG_DONOR_ATOMS
    ]


def find_nearest_arginine_to_target(light_chain, target_atoms):
    candidates = []
    for residue in amino_acid_residues(light_chain):
        if residue.resname != "ARG":
            continue
        donor_atoms = arginine_sidechain_atoms(residue)
        result = min_atom_distance(donor_atoms, target_atoms)
        if result:
            candidates.append({
                "residue_name": residue.resname,
                "pdb_residue_number": residue_number(residue),
                **result,
            })
    candidates.sort(key=lambda item: item["distance_angstrom"])
    return candidates


def get_model(structure):
    models = list(structure.get_models())
    if not models:
        raise ValueError("No coordinate model found in structure file.")
    return models[0]


def parse_structure(path: Path, structure_id: str):
    if not path.exists():
        return None

    suffix = path.suffix.lower()
    if suffix in {".cif", ".mmcif"}:
        parser = MMCIFParser(
            QUIET=True,
            auth_chains=False,
            auth_residues=True,
        )
    else:
        parser = PDBParser(QUIET=True)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        structure = parser.get_structure(structure_id, str(path))

    return structure


def basic_chain_summary(model):
    summary = {}
    for chain in model:
        residues = amino_acid_residues(chain)
        if not residues:
            continue
        numbers = [residue_number(res) for res in residues]
        modified = [
            {"residue": res.resname, "number": residue_number(res)}
            for res in residues
            if res.resname in {"SEP", "TPO", "PTR"}
        ]
        summary[str(chain.id)] = {
            "residue_count_modelled": len(residues),
            "sequence_modelled": chain_sequence(chain),
            "first_residue_number": min(numbers),
            "last_residue_number": max(numbers),
            "modified_residues": modified,
        }
    return summary


def choose_chain(model, requested_id: str, role: str):
    if requested_id in model:
        return model[requested_id]

    # Fallback: identify peptide chains by short length and/or SEP;
    # antibody chains by long sequence. Do not guess between multiple matches.
    candidates = []
    for chain in model:
        residues = amino_acid_residues(chain)
        seq = chain_sequence(chain)
        if role == "peptide" and 8 <= len(residues) <= 30:
            candidates.append(chain)
        elif role in {"light", "heavy"} and len(residues) >= 100:
            candidates.append(chain)

    if len(candidates) == 1:
        return candidates[0]
    return None


def analyze_7k7r(path: Path):
    structure = parse_structure(path, "7K7R")
    if structure is None:
        return {
            "status": "NOT_FOUND",
            "path": str(path.relative_to(ROOT)),
            "note": "7K7R coordinate file is missing.",
        }

    model = get_model(structure)
    chain_summary = basic_chain_summary(model)

    # RCSB's primary coordinate copy: A=light chain, B=heavy chain,
    # C=EBNA1 peptide. D/E/F are the second complex in the asymmetric unit.
    light = choose_chain(model, "A", "light")
    heavy = choose_chain(model, "B", "heavy")
    peptide = choose_chain(model, "C", "peptide")

    if light is None or peptide is None:
        raise ValueError(
            "7K7R: Could not identify primary light-chain A and peptide chain C. "
            "Check the PDB chain identifiers."
        )

    peptide_residues = amino_acid_residues(peptide)
    peptide_atoms = [atom for residue in peptide_residues for atom in heavy_atoms(residue)]

    core_residues = [
        residue for residue in peptide_residues
        if 394 <= residue_number(residue) <= 399
    ]
    core_atoms = [atom for residue in core_residues for atom in heavy_atoms(residue)]

    # Important numbering check: in the repository's 7K7R coordinate file,
    # chain A residue 36 is THR; the nearby ARG is PDB residue 35.
    pdb_residue_36 = residue_by_number(light, 36)
    nearest_arg_all_peptide = find_nearest_arginine_to_target(
        light, peptide_atoms
    )
    nearest_arg_core = (
        find_nearest_arginine_to_target(light, core_atoms)
        if core_atoms else []
    )

    return {
        "status": "ANALYZED",
        "pdb_id": "7K7R",
        "title": "EBNA1 peptide AA386-405 with Fab MS39p2w174",
        "method": "X-ray diffraction",
        "resolution_angstrom": 2.50,
        "coordinate_file": str(path.relative_to(ROOT)),
        "primary_chain_assignment": {
            "light_chain": str(light.id),
            "heavy_chain": str(heavy.id) if heavy is not None else None,
            "antigen_peptide_chain": str(peptide.id),
        },
        "chain_summary": chain_summary,
        "peptide_sequence_modelled": chain_sequence(peptide),
        "peptide_residue_numbers_modelled": [
            residue_number(res) for res in peptide_residues
        ],
        "central_ebna1_motif": {
            "motif": "PPRRPP",
            "expected_ebna1_positions": "394-399",
            "coordinate_residues_found": [
                {"residue": res.resname, "number": residue_number(res)}
                for res in core_residues
            ],
            "sequence_modelled": "".join(
                THREE_TO_ONE[res.resname] for res in core_residues
            ),
        },
        "light_chain_numbering_check": {
            "reference_label_in_project_notes": "Arg36",
            "chain_id": str(light.id),
            "pdb_residue_36_name": (
                pdb_residue_36.resname if pdb_residue_36 else None
            ),
            "pdb_residue_36_number": (
                residue_number(pdb_residue_36) if pdb_residue_36 else None
            ),
            "nearest_arg_to_full_peptide": (
                nearest_arg_all_peptide[0] if nearest_arg_all_peptide else None
            ),
            "nearest_arg_to_PPRRPP_core": (
                nearest_arg_core[0] if nearest_arg_core else None
            ),
            "interpretation": (
                "Use the PDB coordinate residue labels. The repository's 7K7R file "
                "has THR at light-chain PDB residue 36 and ARG at PDB residue 35. "
                "The paper's Arg36 label may use an antibody-numbering convention; "
                "do not equate it with PDB ARG35 without a numbering crosswalk."
            ),
        },
        "scope": (
            "This is an experimentally determined Fab-EBNA1 peptide complex. "
            "It does not contain GLIALCAM or pSer376."
        ),
    }


def analyze_7uqc(path: Path):
    structure = parse_structure(path, "7UQC")
    if structure is None:
        return {
            "status": "NOT_PROVIDED",
            "path_expected": str(path.relative_to(ROOT)),
            "note": (
                "Add the official 7UQC mmCIF file as data/raw/7UQC.cif. "
                "This structure is the phosphorylated GLIALCAM peptide-Fab complex."
            ),
        }

    model = get_model(structure)
    chain_summary = basic_chain_summary(model)

    # With MMCIFParser(auth_chains=False), RCSB label chains are expected:
    # A=light chain, B=heavy chain, C=GlialCAM peptide (first copy).
    light = choose_chain(model, "A", "light")
    heavy = choose_chain(model, "B", "heavy")
    peptide = choose_chain(model, "C", "peptide")

    if light is None or peptide is None:
        raise ValueError(
            "7UQC: Could not identify the primary light chain and peptide chain. "
            "Check that the file is the RCSB mmCIF download and parser uses label chains."
        )

    peptide_residues = amino_acid_residues(peptide)
    modified_serines = [
        res for res in peptide_residues
        if res.resname == "SEP"
    ]
    sep376 = [res for res in modified_serines if residue_number(res) == 376]

    phosphate_atoms = []
    if sep376:
        phosphate_atoms = [
            atom for atom in sep376[0].get_atoms()
            if atom.get_name().strip().upper() in PHOSPHATE_OXYGEN_ATOMS
        ]

    arg36 = residue_by_number(light, 36)
    arg36_is_arg = bool(arg36 and arg36.resname == "ARG")

    arg36_phosphate_distance = None
    if arg36_is_arg and phosphate_atoms:
        arg36_phosphate_distance = min_atom_distance(
            arginine_sidechain_atoms(arg36), phosphate_atoms
        )

    nearest_arg_to_phosphate = (
        find_nearest_arginine_to_target(light, phosphate_atoms)
        if phosphate_atoms else []
    )

    observed_modified_positions = [
        residue_number(res) for res in modified_serines
    ]

    return {
        "status": "ANALYZED",
        "pdb_id": "7UQC",
        "title": "Phospho-GLIALCAM peptide AA370-389 with Fab MS39p2w174",
        "method": "X-ray diffraction",
        "resolution_angstrom": 2.65,
        "coordinate_file": str(path.relative_to(ROOT)),
        "primary_chain_assignment": {
            "light_chain": str(light.id),
            "heavy_chain": str(heavy.id) if heavy is not None else None,
            "antigen_peptide_chain": str(peptide.id),
        },
        "chain_summary": chain_summary,
        "peptide_sequence_modelled_parent_residues": chain_sequence(peptide),
        "phosphorylated_serine_positions_modelled": observed_modified_positions,
        "pSer376_present_in_coordinate_model": bool(sep376),
        "project_single_site_pSer376_comparison": {
            "project_modelled_sites": [376],
            "structure_modelled_sites": observed_modified_positions,
            "additional_phosphorylation_beyond_project_model": [
                pos for pos in observed_modified_positions if pos != 376
            ],
            "note": (
                "The deposited 7UQC coordinate model may include additional "
                "phosphorylated serines (for example Ser377). Report the actual "
                "modified positions instead of describing it as a pSer376-only model."
            ),
        },
        "light_chain_Arg36_phosphate_proximity": {
            "pdb_chain": str(light.id),
            "pdb_residue_36_name": arg36.resname if arg36 else None,
            "is_arg36_in_coordinate_numbering": arg36_is_arg,
            "minimum_donor_to_phosphate_oxygen_distance": arg36_phosphate_distance,
            "nearest_light_chain_arginine_to_pSer376_phosphate": (
                nearest_arg_to_phosphate[0] if nearest_arg_to_phosphate else None
            ),
            "interpretation": (
                "Distances are coordinate-based proximity measurements. "
                "They are not by themselves proof of a hydrogen bond or binding energy. "
                "If PDB residue 36 is not ARG, retain the numbering distinction."
            ),
        },
        "scope": (
            "This is the relevant experimentally determined phosphorylated-GLIALCAM "
            "peptide-Fab co-structure. Confirm the modelled SEP positions directly "
            "from the coordinate file; this project models only pSer376 in its simple PTM table."
        ),
    }


def main():
    ensure_directory(REPORTS)
    ensure_directory(FIGURES)

    print("=" * 60)
    print("STAGE 6 - STRUCTURAL SUMMARY")
    print("=" * 60)

    if not PDB_7K7R.exists():
        raise FileNotFoundError(
            f"Required file missing: {PDB_7K7R}\n"
            "The repository already uses 7K7R.pdb; restore it to data/raw."
        )

    result_7k7r = analyze_7k7r(PDB_7K7R)

    if CIF_7UQC.exists():
        result_7uqc = analyze_7uqc(CIF_7UQC)
    elif PDB_7UQC_FALLBACK.exists():
        result_7uqc = analyze_7uqc(PDB_7UQC_FALLBACK)
    else:
        result_7uqc = analyze_7uqc(CIF_7UQC)

    screenshots = [
        "results/figures/7K7R_genel.png",
        "results/figures/7K7R_baglanma_cebi.png",
        "results/figures/7UQC_genel.png",
        "results/figures/7UQC_baglanma_cebi.png",
    ]
    screenshot_status = {
        relative_path: (ROOT / relative_path).exists()
        for relative_path in screenshots
    }

    report = {
        "analysis": "Experimental structural inspection of MS39p2w174-Fab peptide complexes",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "structures": {
            "7K7R": result_7k7r,
            "7UQC": result_7uqc,
        },
        "screenshots": screenshot_status,
        "scientific_interpretation": {
            "7K7R": (
                "EBNA1 AA386-405 peptide bound to Fab MS39p2w174. "
                "The coordinate model is not a GLIALCAM-pSer376 complex."
            ),
            "7UQC": (
                "Phosphorylated GLIALCAM AA370-389 peptide bound to the same Fab. "
                "Check whether more than one serine is phosphorylated in the deposited model."
            ),
            "overall_limit": (
                "The structures are crystallographic snapshots. Contact distances and "
                "visual proximity do not independently establish in-vivo disease causation."
            ),
        },
    }

    OUTPUT_JSON.write_text(
        json.dumps(report, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )

    lines = [
        "STRUCTURAL ANALYSIS SUMMARY",
        "=" * 60,
        f"Generated UTC: {report['generated_at_utc']}",
        "",
        "7K7R - EBNA1-Fab complex",
        "- Chain A: light chain; chain B: heavy chain; chain C: EBNA1 peptide (primary copy).",
        f"- Status: {result_7k7r['status']}",
    ]
    if result_7k7r.get("status") == "ANALYZED":
        numbering = result_7k7r["light_chain_numbering_check"]
        lines.extend([
            f"- Modelled peptide sequence: {result_7k7r['peptide_sequence_modelled']}",
            f"- PPRRPP core in coordinates: {result_7k7r['central_ebna1_motif']['sequence_modelled']}",
            f"- Light-chain PDB residue 36: {numbering['pdb_residue_36_name']}",
            f"- Nearest ARG to PPRRPP core: {numbering['nearest_arg_to_PPRRPP_core']}",
            f"- Numbering note: {numbering['interpretation']}",
        ])
    lines.extend([
        "",
        "7UQC - phosphorylated GLIALCAM-Fab complex",
        f"- Status: {result_7uqc['status']}",
    ])
    if result_7uqc.get("status") == "ANALYZED":
        lines.extend([
            f"- Modelled phosphorylated serine positions: {result_7uqc['phosphorylated_serine_positions_modelled']}",
            f"- pSer376 present: {result_7uqc['pSer376_present_in_coordinate_model']}",
            f"- Arg36-to-phosphate proximity: {result_7uqc['light_chain_Arg36_phosphate_proximity']['minimum_donor_to_phosphate_oxygen_distance']}",
        ])
    else:
        lines.append("- Add data/raw/7UQC.cif to include the phosphorylated GLIALCAM complex.")
    lines.extend([
        "",
        "SCIENTIFIC LIMITATIONS",
        "- A coordinate distance is not, by itself, proof of a hydrogen bond.",
        "- 7K7R contains EBNA1 peptide; 7UQC contains phosphorylated GLIALCAM peptide.",
        "- The deposited 7UQC model may contain more than pSer376; report all observed SEP positions.",
        "- These structures do not establish disease causation.",
        "",
        "Screenshot files (manually captured in Mol*):",
    ])
    for path_text, exists in screenshot_status.items():
        lines.append(f"- {path_text}: {'FOUND' if exists else 'NOT YET ADDED'}")

    OUTPUT_TXT.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print("\n7K7R:", result_7k7r["status"])
    print("7UQC:", result_7uqc["status"])
    print("JSON saved:", OUTPUT_JSON.relative_to(ROOT))
    print("TXT saved:", OUTPUT_TXT.relative_to(ROOT))
    print("Note: this script analyses coordinate files; Mol* screenshots are captured manually.")


if __name__ == "__main__":
    main()
