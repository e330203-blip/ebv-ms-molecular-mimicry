
from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
import json
import subprocess
import sys

import pandas as pd
from Bio import Align
from Bio.Align import substitution_matrices


# ============================================================
# 1. PROJECT CONFIGURATION
# ============================================================

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
REPORTS = ROOT / "results" / "reports"

STAGES = [
    SRC / "01_veri_kontrol.py",
    SRC / "02_hizalama.py",
    SRC / "03_iedb_analiz.py",
    SRC / "04_yapi_ozet.py",
]

BLAST_REPORT = REPORTS / "blast_epitop.txt"
ALIGNMENT_METADATA = TABLES / "hizalama_metadata.json"
PHYSICOCHEM_CSV = TABLES / "hizalama_ve_ozellikler.csv"
IEDB_SUMMARY_CSV = TABLES / "iedb_ozet_bcell.csv"
STRUCTURE_JSON = REPORTS / "yapi_ozet.json"

EVIDENCE_CSV = TABLES / "kanit_matrisi.csv"
EVIDENCE_JSON = REPORTS / "kanit_matrisi.json"
NEGATIVE_CONTROL_JSON = REPORTS / "negative_kontrol.json"

MATRIX_NAME = "PAM30"
GAP_OPEN = -9
GAP_EXTEND = -1
MIN_SHARED_MOTIF_LENGTH = 4


# ============================================================
# 2. COMMON UTILITIES
# ============================================================

def ensure_directory(path: Path) -> None:
    if path.exists() and not path.is_dir():
        raise NotADirectoryError(f"This path is not a directory: {path}")
    path.mkdir(parents=True, exist_ok=True)


def read_json(path: Path) -> dict:
    if not path.exists():
        raise FileNotFoundError(f"Required JSON output not found: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def read_fasta_sequence(path: Path) -> str:
    if not path.exists():
        raise FileNotFoundError(f"FASTA file not found: {path}")
    lines = path.read_text(encoding="utf-8").splitlines()
    headers = [line for line in lines if line.startswith(">")]
    if len(headers) != 1:
        raise ValueError(f"Expected exactly one FASTA record in {path.name}")
    sequence = "".join(
        line.strip() for line in lines
        if line.strip() and not line.startswith(">")
    ).upper()
    if not sequence:
        raise ValueError(f"Empty FASTA sequence: {path}")
    return sequence


def longest_common_substring(seq_a: str, seq_b: str) -> tuple[str, int]:
    """Find the longest exact contiguous substring shared by two sequences."""
    previous = [0] * (len(seq_b) + 1)
    best_length = 0
    best_end = 0

    for i, aa_a in enumerate(seq_a):
        current = [0]
        for j, aa_b in enumerate(seq_b):
            if aa_a == aa_b:
                value = previous[j] + 1
                current.append(value)
                if value > best_length:
                    best_length = value
                    best_end = i + 1
            else:
                current.append(0)
        previous = current

    return seq_a[best_end - best_length:best_end], best_length


def run_stage(script_path: Path) -> None:
    if not script_path.exists():
        raise FileNotFoundError(f"Stage script not found: {script_path}")

    relative = script_path.relative_to(ROOT)
    print("\n" + "=" * 65)
    print(f"RUNNING: {relative}")
    print("=" * 65)

    result = subprocess.run(
        [sys.executable, str(script_path)],
        cwd=ROOT,
        text=True,
        check=False,
    )

    if result.returncode != 0:
        raise subprocess.CalledProcessError(
            result.returncode,
            [sys.executable, str(script_path)],
        )


def calculate_local_alignment_metrics(query: str, subject: str) -> dict:
    aligner = Align.PairwiseAligner()
    aligner.mode = "local"
    aligner.substitution_matrix = substitution_matrices.load(MATRIX_NAME)
    aligner.open_gap_score = GAP_OPEN
    aligner.extend_gap_score = GAP_EXTEND

    alignments = aligner.align(query, subject)
    if len(alignments) == 0:
        return {
            "score": 0.0,
            "alignment_length": 0,
            "identities": 0,
            "identity_percent": 0.0,
            "query_coverage_percent": 0.0,
            "subject_coverage_percent": 0.0,
            "alignment_text": "No local alignment returned",
        }

    alignment = alignments[0]
    indices = alignment.indices
    alignment_length = int(indices.shape[1])
    identities = 0
    query_positions = set()
    subject_positions = set()

    for column in range(alignment_length):
        q = int(indices[0, column])
        s = int(indices[1, column])
        if q < 0 or s < 0:
            continue
        query_positions.add(q)
        subject_positions.add(s)
        if query[q] == subject[s]:
            identities += 1

    identity_percent = (
        identities / alignment_length * 100
        if alignment_length else 0.0
    )

    return {
        "score": float(alignment.score),
        "alignment_length": alignment_length,
        "identities": identities,
        "identity_percent": identity_percent,
        "query_coverage_percent": (
            len(query_positions) / len(query) * 100 if query else 0.0
        ),
        "subject_coverage_percent": (
            len(subject_positions) / len(subject) * 100 if subject else 0.0
        ),
        "alignment_text": str(alignment),
    }


# ============================================================
# 3. NEGATIVE CONTROL: EBNA1 RESIDUES 1-20
# ============================================================

def run_negative_control() -> dict:
    full_ebna1 = read_fasta_sequence(RAW / "EBNA1_P03211.fasta")
    glial_target = read_fasta_sequence(
        PROCESSED / "GLIALCAM_Ser376_370-389.fasta"
    )

    control_sequence = full_ebna1[:20]
    if len(control_sequence) != 20:
        raise ValueError("EBNA1 negative-control segment is not 20 aa long.")

    metrics = calculate_local_alignment_metrics(
        control_sequence,
        glial_target,
    )
    motif, motif_length = longest_common_substring(
        control_sequence,
        glial_target,
    )

    # Do not judge a tiny local alignment from percent identity alone:
    # 2/2 identities can still cover only 10% of each 20-aa sequence.
    acceptance_checks = {
        "shared_segment_below_4_aa": (
            motif_length < MIN_SHARED_MOTIF_LENGTH
        ),
        "alignment_length_at_most_3": (
            metrics["alignment_length"] <= 3
        ),
        "query_coverage_at_most_20_percent": (
            metrics["query_coverage_percent"] <= 20.0
        ),
        "subject_coverage_at_most_20_percent": (
            metrics["subject_coverage_percent"] <= 20.0
        ),
    }
    passed = all(acceptance_checks.values())

    return {
        "control_name": "EBNA1 residues 1-20",
        "control_sequence": control_sequence,
        "comparison_target": "GLIALCAM residues 370-389",
        "target_sequence": glial_target,
        "alignment_parameters": {
            "algorithm": "Smith-Waterman local alignment",
            "substitution_matrix": MATRIX_NAME,
            "gap_open": GAP_OPEN,
            "gap_extend": GAP_EXTEND,
        },
        "alignment": metrics,
        "longest_exact_shared_segment": motif,
        "longest_exact_shared_segment_length": motif_length,
        "acceptance_rule": acceptance_checks,
        "passed": passed,
        "interpretation": (
            "This is a sequence-region negative control, not a biological negative assay. "
            "A very short local alignment can show 100% identity while covering very little "
            "of the sequences; therefore coverage and alignment length are reported too."
        ),
    }


# ============================================================
# 4. BUILD FOUR-LAYER EVIDENCE MATRIX
# ============================================================

def build_evidence_matrix(negative_control: dict) -> dict:
    alignment_meta = read_json(ALIGNMENT_METADATA)
    structure_meta = read_json(STRUCTURE_JSON)

    if not PHYSICOCHEM_CSV.exists():
        raise FileNotFoundError(PHYSICOCHEM_CSV)
    if not IEDB_SUMMARY_CSV.exists():
        raise FileNotFoundError(IEDB_SUMMARY_CSV)

    physicochemical = pd.read_csv(PHYSICOCHEM_CSV)
    iedb_summary = pd.read_csv(IEDB_SUMMARY_CSV).fillna(0)

    alignment = alignment_meta.get(
        "alignment_results", alignment_meta.get("alignment", {})
    )
    alignment_parameters = alignment_meta.get("alignment_parameters", {})
    motifs = alignment.get("shared_motifs", [])

    seq_layer = {
        "layer": "Sequence",
        "evidence_type": "Computational sequence comparison",
        "status": "Candidate sequence-level similarity",
        "observation": {
            "algorithm": alignment_parameters.get(
                "algorithm", "Smith-Waterman local alignment"
            ),
            "matrix": alignment_parameters.get("matrix"),
            "alignment_score": alignment.get("score"),
            "alignment_length": alignment.get("length"),
            "identities": alignment.get("identities"),
            "identity_percent": alignment.get("identity_percent"),
            "query_coverage_percent": alignment.get("query_coverage_percent"),
            "subject_coverage_percent": alignment.get("subject_coverage_percent"),
            "shared_motifs": motifs,
        },
        "interpretation": (
            "A short local sequence alignment and a shared short motif are computational "
            "similarity signals only. They do not establish antibody cross-reactivity."
        ),
        "limitations": [
            "The local alignment covers only part of the 20-aa query and subject.",
            "A short proline/arginine-rich motif can occur by chance.",
            "The negative control is evaluated separately below."
        ],
        "source_files": [
            "results/tables/hizalama_metadata.json",
            "results/reports/blast_epitop.txt",
            "results/reports/local_alignment_details.txt",
        ],
    }

    iedb_rows = []
    for _, row in iedb_summary.iterrows():
        iedb_rows.append({
            "dataset": str(row.get("dataset", "")),
            "total_assay_records": int(row.get("total_assay_records", 0)),
            "positive_records": int(row.get("positive_records", 0)),
            "negative_records": int(row.get("negative_records", 0)),
            "phosphorylation_annotated_records": int(
                row.get("phosphorylation_annotated_records", 0)
            ),
        })

    iedb_layer = {
        "layer": "IEDB B-cell assays",
        "evidence_type": "Curated database assay records",
        "status": "Database records summarized; target-specific interpretation required",
        "observation": iedb_rows,
        "interpretation": (
            "These counts summarize the exported B-cell assay records for the source "
            "proteins. Unless an individual record is verified to cover the exact target "
            "epitope and its assay conditions, the counts must not be described as evidence "
            "that the same antibody cross-reacts with both peptides."
        ),
        "limitations": [
            "Protein-level export counts are not the same as target-epitope-specific counts.",
            "Positive and negative outcomes depend on each reported assay and its conditions.",
            "A missing record is not a negative experimental result.",
            "Phosphorylation annotation counts are not automatically specific to Ser376."
        ],
        "source_files": [
            "data/raw/iedb_ebna1_bcell.csv",
            "data/raw/iedb_glialcam_bcell.csv",
            "results/tables/iedb_ozet_bcell.csv",
            "results/tables/iedb_kayit_denetime.csv",
        ],
    }

    def get_sample(name: str) -> dict:
        rows = physicochemical.loc[physicochemical["Sample"] == name]
        if rows.empty:
            raise ValueError(f"Sample missing from physicochemical CSV: {name}")
        return rows.iloc[0].to_dict()

    ser = get_sample("GLIALCAM_Ser376")
    pser = get_sample("GLIALCAM_pSer376")

    gravy_delta = float(pser["GRAVY"]) - float(ser["GRAVY"])
    mass_delta = (
        float(pser["Molecular_Weight_Da"])
        - float(ser["Molecular_Weight_Da"])
    )
    charge_delta = (
        float(pser["Net_Charge_pH7_4"])
        - float(ser["Net_Charge_pH7_4"])
    )

    glialcam_iedb = next(
        (row for row in iedb_rows if row["dataset"].upper() == "GLIALCAM"),
        None,
    )

    ptm_layer = {
        "layer": "PTM / phosphorylation",
        "evidence_type": "Modelled physicochemical correction plus database annotations",
        "status": "pSer376 modelled; corrections are explicit assumptions",
        "observation": {
            "GRAVY_Ser376": float(ser["GRAVY"]),
            "GRAVY_pSer376": float(pser["GRAVY"]),
            "delta_GRAVY": gravy_delta,
            "mass_Ser376_Da": float(ser["Molecular_Weight_Da"]),
            "mass_pSer376_Da": float(pser["Molecular_Weight_Da"]),
            "delta_mass_Da": mass_delta,
            "net_charge_Ser376_pH7_4": float(ser["Net_Charge_pH7_4"]),
            "net_charge_pSer376_pH7_4": float(pser["Net_Charge_pH7_4"]),
            "delta_net_charge": charge_delta,
            "phosphorylation_mass_shift_assumption_Da": alignment_meta.get(
                "physicochemical_parameters", {}
            ).get("phosphate_average_mass_shift_Da"),
            "phosphorylation_charge_assumption": alignment_meta.get(
                "physicochemical_parameters", {}
            ).get("phosphate_charge_adjustment"),
            "iedb_glialcam_phosphorylation_annotated_record_count_dataset_level": (
                glialcam_iedb["phosphorylation_annotated_records"]
                if glialcam_iedb else None
            ),
        },
        "interpretation": (
            "The pSer376 row is a computationally modelled state. Standard-sequence GRAVY "
            "does not encode phosphorylation; the mass and charge changes are the chosen "
            "project corrections, not measurements of this particular peptide."
        ),
        "limitations": [
            "The -2.0 charge shift is an approximation; site-specific ionization is not computed.",
            "The IEDB phosphorylation count is dataset-level and is not necessarily Ser376-specific.",
            "The single-site pSer376 model must be distinguished from structures that may include pSer377 too."
        ],
        "source_files": [
            "results/tables/hizalama_ve_ozellikler.csv",
            "results/tables/hizalama_metadata.json",
            "data/processed/GLIALCAM_states.json",
            "results/tables/iedb_ozet_bcell.csv",
        ],
    }

    struct_7k7r = structure_meta.get("structures", {}).get("7K7R", {})
    struct_7uqc = structure_meta.get("structures", {}).get("7UQC", {})
    both_structures = (
        struct_7k7r.get("status") == "ANALYZED"
        and struct_7uqc.get("status") == "ANALYZED"
    )

    structure_layer = {
        "layer": "3D structure",
        "evidence_type": "Experimental X-ray coordinate models",
        "status": (
            "Both EBNA1 and phosphorylated-GLIALCAM complexes analysed"
            if both_structures
            else "7K7R analysed; add 7UQC to complete PTM structural comparison"
        ),
        "observation": {
            "7K7R": {
                "status": struct_7k7r.get("status"),
                "title": struct_7k7r.get("title"),
                "resolution_angstrom": struct_7k7r.get("resolution_angstrom"),
                "chain_assignment": struct_7k7r.get("primary_chain_assignment"),
                "light_chain_numbering_check": struct_7k7r.get(
                    "light_chain_numbering_check"
                ),
            },
            "7UQC": {
                "status": struct_7uqc.get("status"),
                "title": struct_7uqc.get("title"),
                "resolution_angstrom": struct_7uqc.get("resolution_angstrom"),
                "chain_assignment": struct_7uqc.get("primary_chain_assignment"),
                "phosphorylated_serine_positions_modelled": struct_7uqc.get(
                    "phosphorylated_serine_positions_modelled"
                ),
                "light_chain_Arg36_phosphate_proximity": struct_7uqc.get(
                    "light_chain_Arg36_phosphate_proximity"
                ),
            },
        },
        "interpretation": (
            "7K7R is the EBNA1 peptide-Fab complex. 7UQC is the phosphorylated GLIALCAM "
            "peptide-Fab complex. They provide separate structural observations; residue "
            "labels, phosphorylation sites, and contact geometry must be reported from "
            "each coordinate file."
        ),
        "limitations": [
            "7K7R alone does not contain GLIALCAM or pSer376.",
            "7UQC may contain more than one phosphorylated serine; inspect the deposited SEP residues.",
            "A short interatomic distance is not by itself proof of a hydrogen bond.",
            "Crystallographic complexes do not establish disease causation in vivo."
        ],
        "source_files": [
            "data/raw/7K7R.pdb",
            "data/raw/7UQC.cif",
            "results/reports/yapi_ozet.json",
            "results/figures/7K7R_genel.png",
            "results/figures/7K7R_baglanma_cebi.png",
            "results/figures/7UQC_genel.png",
            "results/figures/7UQC_baglanma_cebi.png",
        ],
    }

    # The evidence matrix contains exactly four scientific evidence layers.
    # The negative sequence-region control is reported separately so that it
    # is not misrepresented as a fifth evidence category or a biological assay.
    layers = [seq_layer, iedb_layer, ptm_layer, structure_layer]

    return {
        "analysis": "Four-layer evidence matrix for EBNA1-GLIALCAM computational prototype",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "evidence_layers": layers,
        "negative_control": negative_control,
        "overall_interpretation": (
            "No single combined mimicry score is calculated. The four evidence layers "
            "represent different data types and must be interpreted independently. "
            "The prototype is a research aid, not a diagnostic system."
        ),
    }


# ============================================================
# 5. WRITE PIPELINE OUTPUTS
# ============================================================

def write_pipeline_outputs(evidence: dict) -> None:
    ensure_directory(TABLES)
    ensure_directory(REPORTS)

    NEGATIVE_CONTROL_JSON.write_text(
        json.dumps(evidence["negative_control"], indent=2, ensure_ascii=False),
        encoding="utf-8",
    )
    EVIDENCE_JSON.write_text(
        json.dumps(evidence, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )

    table_rows = []
    for layer in evidence["evidence_layers"]:
        table_rows.append({
            "Layer": layer["layer"],
            "Evidence_Type": layer["evidence_type"],
            "Status": layer["status"],
            "Observation_JSON": json.dumps(
                layer["observation"], ensure_ascii=False
            ),
            "Interpretation": layer["interpretation"],
            "Limitations": " | ".join(layer["limitations"]),
            "Source_Files": " | ".join(layer["source_files"]),
        })

    pd.DataFrame(table_rows).to_csv(
        EVIDENCE_CSV,
        index=False,
        encoding="utf-8-sig",
    )

    print("\nPipeline outputs saved:")
    print(EVIDENCE_CSV.relative_to(ROOT))
    print(EVIDENCE_JSON.relative_to(ROOT))
    print(NEGATIVE_CONTROL_JSON.relative_to(ROOT))


# ============================================================
# 6. MAIN PIPELINE: RUN STAGES 01-04 IN ORDER
# ============================================================

def main():
    ensure_directory(TABLES)
    ensure_directory(REPORTS)

    missing_inputs = [
        path for path in [
            RAW / "EBNA1_P03211.fasta",
            RAW / "GLIALCAM_Q14CZ8.fasta",
            RAW / "7K7R.pdb",
            RAW / "iedb_ebna1_bcell.csv",
            RAW / "iedb_glialcam_bcell.csv",
        ]
        if not path.exists()
    ]

    if missing_inputs:
        formatted = "\n".join(f"- {p.relative_to(ROOT)}" for p in missing_inputs)
        raise FileNotFoundError(
            "Required project input files are missing:\n" + formatted
        )

    print("\nStarting integrated project pipeline.")
    print("The pipeline runs stages 01 -> 02 -> 03 -> 04 in order.")

    for stage in STAGES:
        run_stage(stage)

    negative_control = run_negative_control()
    evidence = build_evidence_matrix(negative_control)
    write_pipeline_outputs(evidence)

    print("\n" + "=" * 65)
    print("PIPELINE COMPLETED")
    print("=" * 65)
    print("Negative control:", "PASS" if negative_control["passed"] else "REVIEW")
    print("Remember: the evidence matrix is not a diagnostic score.")


if __name__ == "__main__":
    main()
