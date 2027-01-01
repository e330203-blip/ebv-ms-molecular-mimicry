
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import re

import pandas as pd


# ============================================================
# 1. DOSYA YOLLARI VE ANALİZ AYARLARI
# ============================================================

ROOT = Path(__file__).resolve().parents[1]

RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"

TABLES = ROOT / "results" / "tables"
REPORTS = ROOT / "results" / "reports"

INPUTS = {
    "EBNA1": {
        "file": "iedb_ebna1_bcell.csv",
        "own_target": "ebna1"
    },
    "GLIALCAM": {
        "file": "iedb_glialcam_bcell.csv",
        "own_target": "glialcam"
    }
}

TARGET_FILES = {
    "ebna1": PROCESSED / "EBNA1_386-405.fasta",
    "glialcam": PROCESSED / "GLIALCAM_Ser376_370-389.fasta"
}

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")

# Dört veya daha fazla ardışık aynı amino asidi
# aday eşleşme olarak raporlayacağız.
MIN_SHARED_LENGTH = 4


# ============================================================
# 2. KLASÖR KONTROLÜ
# ============================================================

def create_directory(path):

    if path.exists() and not path.is_dir():
        raise NotADirectoryError(
            f"Bu yol klasör değil, dosya: {path}"
        )

    path.mkdir(parents=True, exist_ok=True)


def prepare_directories():

    for folder in [PROCESSED, TABLES, REPORTS]:
        create_directory(folder)


# ============================================================
# 3. FASTA OKUMA
# ============================================================

def read_fasta(path):

    if not path.exists():
        raise FileNotFoundError(
            f"FASTA dosyası bulunamadı: {path}"
        )

    lines = path.read_text(
        encoding="utf-8"
    ).splitlines()

    headers = [
        line for line in lines
        if line.startswith(">")
    ]

    if len(headers) != 1:
        raise ValueError(
            f"Tek FASTA kaydı bekleniyor: {path.name}"
        )

    sequence = "".join(
        line.strip()
        for line in lines
        if line and not line.startswith(">")
    ).upper()

    if not sequence:
        raise ValueError(
            f"FASTA dizisi boş: {path.name}"
        )

    if set(sequence) - VALID_AA:
        raise ValueError(
            f"Geçersiz amino asit karakterleri: {path.name}"
        )

    return sequence


# ============================================================
# 4. SHA256 HASH
# ============================================================

def calculate_sha256(path):

    digest = hashlib.sha256()

    with open(path, "rb") as file:

        for block in iter(
            lambda: file.read(65536),
            b""
        ):
            digest.update(block)

    return digest.hexdigest()


# ============================================================
# 5. KOLON ADLARINI NORMALLEŞTİRME
# ============================================================

def normalize_column_name(name):

    return re.sub(
        r"[^a-z0-9]",
        "",
        str(name).lower()
    )


def find_column(df, candidates):

    normalized_columns = {
        normalize_column_name(column): column
        for column in df.columns
    }

    for candidate in candidates:

        key = normalize_column_name(candidate)

        if key in normalized_columns:
            return normalized_columns[key]

    return None


# IEDB dışa aktarımlarında kullanılabilecek
# farklı kolon adlarını eşleştireceğiz.

COLUMN_ALIASES = {

    "sequence": [
        "Linear Sequence",
        "Epitope Linear Sequence",
        "Epitope Sequence",
        "Epitope Name",
        "Structure Description"
    ],

    "outcome": [
        "Assay Qualitative Measure",
        "Qualitative Measure"
    ],

    "assay_id": [
        "Assay ID",
        "IEDB Assay ID",
        "B Cell ID"
    ],

    "host": [
        "Host Name",
        "Host Organism",
        "Host"
    ],

    "source_organism": [
        "Epitope Source Organism",
        "Source Organism",
        "Epitope Species"
    ],

    "source_molecule": [
        "Epitope Source Molecule",
        "Epitope Molecule Parent",
        "Parent Source Antigen Name"
    ],

    "pmid": [
        "Reference PMID",
        "PubMed ID",
        "PMID"
    ],

    "reference_title": [
        "Reference Title",
        "Reference Name"
    ],

    "assay_method": [
        "Assay Method",
        "Assay Description"
    ]
}


# ============================================================
# 6. DİZİ TEMİZLEME
# ============================================================

def clean_sequence(value):

    if value is None:
        return ""

    sequence = re.sub(
        r"\s+",
        "",
        str(value).upper()
    )

    # Yalnızca standart amino asit kodlarını kabul et.
    if len(sequence) < 4:
        return ""

    if set(sequence) - VALID_AA:
        return ""

    return sequence


# ============================================================
# 7. ASSAY SONUCUNU SINIFLANDIRMA
# ============================================================

def classify_outcome(value):

    text = str(value).strip().lower()

    if not text:
        return "Missing"

    if "positive" in text:
        return "Positive"

    if "negative" in text:
        return "Negative"

    return "Other / Unclassified"


# ============================================================
# 8. HOST ORGANİZMASINI SINIFLANDIRMA
# ============================================================

def classify_host(value):

    text = str(value).strip().lower()

    if not text:
        return "Unknown"

    if (
        "homo sapiens" in text
        or "human" in text
        or "9606" in text
    ):
        return "Human"

    return "Other / Check"


# ============================================================
# 9. EN UZUN ORTAK ARDIŞIK DİZİ
# ============================================================

def longest_common_substring(seq_a, seq_b):

    if not seq_a or not seq_b:
        return "", 0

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

    shared = seq_a[
        best_end - best_length:best_end
    ]

    return shared, best_length


# ============================================================
# 10. EŞLEŞME SINIFLANDIRMASI
# ============================================================

def classify_sequence_match(sequence, target):

    if not sequence:
        return "Sequence unavailable"

    if sequence == target:
        return "Exact sequence match"

    if sequence in target or target in sequence:
        return "Exact subsequence match"

    shared, length = longest_common_substring(
        sequence,
        target
    )

    if length >= MIN_SHARED_LENGTH:
        return f"Shared segment ({length} aa)"

    return "No shared segment >= threshold"


# ============================================================
# 11. FOSFORİLASYON ANOTASYONU
# ============================================================

def detect_phosphorylation(text):

    if not text:
        return False

    pattern = (
        r"phosph"
        r"|pser"
        r"|p-ser"
    )

    return bool(
        re.search(
            pattern,
            str(text),
            flags=re.IGNORECASE
        )
    )


# ============================================================
# 12. CSV OKUMA VE KOLON EŞLEŞTİRME
# ============================================================

def load_iedb_file(path):

    if not path.exists():
        raise FileNotFoundError(
            "\nIEDB dosyası bulunamadı:\n"
            f"{path}\n\n"
            "Dosyanın data/raw klasörüne yüklendiğini "
            "ve dosya adının doğru olduğunu kontrol et."
        )

    df = pd.read_csv(
        path,
        dtype=str,
        encoding="utf-8-sig",
        keep_default_na=False
    )

    # Başlıkların başındaki ve sonundaki boşlukları temizle.
    df.columns = [
        str(column).strip()
        for column in df.columns
    ]

    return df


def resolve_columns(df):

    mapping = {}

    for field, aliases in COLUMN_ALIASES.items():

        mapping[field] = find_column(
            df,
            aliases
        )

    modification_aliases = [
        "Epitope Modifications",
        "Epitope Modified Residues"
    ]

    mapping["modifications"] = [
        find_column(df, [alias])
        for alias in modification_aliases
    ]

    mapping["modifications"] = [
        column
        for column in mapping["modifications"]
        if column is not None
    ]

    return mapping


# ============================================================
# 13. TEK BİR IEDB VERİ SETİNİ ANALİZ ET
# ============================================================

def analyze_dataset(dataset_name, config, targets):

    input_path = RAW / config["file"]

    print(f"\n=== {dataset_name} DATASET ===")
    print("Dosya:", input_path.name)

    df = load_iedb_file(input_path)

    mapping = resolve_columns(df)

    sequence_column = mapping["sequence"]

    if sequence_column is None:

        raise ValueError(
            "\nEpitope sequence kolonu bulunamadı.\n"
            "CSV kolonları:\n"
            + "\n".join(map(str, df.columns))
            + "\n\nCSV başlıklarını kontrol et."
        )

    print("Toplam kayıt:", len(df))

    print("\nKolon eşleştirmeleri:")

    for key, value in mapping.items():
        print(f"{key}: {value}")

    # Orijinal kayıtları değiştirmeden kopyala.
    audit = df.copy()

    audit.insert(
        0,
        "analysis_dataset",
        dataset_name
    )

    audit.insert(
        1,
        "analysis_source_file",
        input_path.name
    )

    audit.insert(
        2,
        "analysis_source_row",
        range(1, len(audit) + 1)
    )

    # Dizi sütununu temizle.
    sequences = df[sequence_column].apply(
        clean_sequence
    )

    audit["analysis_epitope_sequence"] = (
        sequences
    )

    # Assay sonuçları.
    outcome_column = mapping["outcome"]

    if outcome_column:

        audit["analysis_outcome"] = (
            df[outcome_column].apply(
                classify_outcome
            )
        )

    else:

        audit["analysis_outcome"] = "Missing"

    # Host organizması.
    host_column = mapping["host"]

    if host_column:

        audit["analysis_host_status"] = (
            df[host_column].apply(
                classify_host
            )
        )

    else:

        audit["analysis_host_status"] = (
            "Host column unavailable"
        )

    # Kaynak organizma.
    source_column = mapping["source_organism"]

    if source_column:

        audit["analysis_source_organism"] = (
            df[source_column]
        )

    else:

        audit["analysis_source_organism"] = (
            "Source organism column unavailable"
        )

    # Kaynak molekül / protein.
    molecule_column = mapping["source_molecule"]

    if molecule_column:

        audit["analysis_source_molecule"] = (
            df[molecule_column]
        )

    else:

        audit["analysis_source_molecule"] = ""

    # Fosforilasyon açıklamalarını birleştir.
    modification_columns = mapping["modifications"]

    if modification_columns:

        modification_text = df[
            modification_columns
        ].astype(str).agg(
            " | ".join,
            axis=1
        )

    else:

        modification_text = pd.Series(
            [""] * len(df),
            index=df.index
        )

    audit["analysis_modification_text"] = (
        modification_text
    )

    audit["analysis_phosphorylation_annotation"] = (
        modification_text.apply(
            detect_phosphorylation
        )
    )

    # Her IEDB peptidini iki hedef diziyle karşılaştır.
    for target_name, target_sequence in targets.items():

        shared_results = [
            longest_common_substring(
                sequence,
                target_sequence
            )
            for sequence in sequences
        ]

        audit[
            f"shared_segment_{target_name}"
        ] = [
            result[0]
            for result in shared_results
        ]

        audit[
            f"shared_length_{target_name}"
        ] = [
            result[1]
            for result in shared_results
        ]

        audit[
            f"match_class_{target_name}"
        ] = [
            classify_sequence_match(
                sequence,
                target_sequence
            )
            for sequence in sequences
        ]

    # Kayıt sayıları.
    outcomes = audit["analysis_outcome"]

    assay_id_column = mapping["assay_id"]

    if assay_id_column:

        unique_assays = (
            df[assay_id_column]
            .replace("", pd.NA)
            .nunique()
        )

    else:

        unique_assays = None

    unique_sequences = (
        sequences.replace("", pd.NA).nunique()
    )

    own_target = config["own_target"]

    own_match_class = (
        audit[f"match_class_{own_target}"]
    )

    exact_matches = own_match_class.isin([
        "Exact sequence match",
        "Exact subsequence match"
    ]).sum()

    summary = {

        "dataset": dataset_name,
        "target_protein": own_target.upper(),
        "input_file": input_path.name,

        "total_assay_records": len(audit),
        "unique_assay_ids": unique_assays,
        "unique_epitope_sequences": unique_sequences,

        "positive_records": int(
            (outcomes == "Positive").sum()
        ),

        "negative_records": int(
            (outcomes == "Negative").sum()
        ),

        "other_or_missing_outcome_records": int(
            outcomes.isin([
                "Other / Unclassified",
                "Missing"
            ]).sum()
        ),

        "human_host_records": int(
            (
                audit["analysis_host_status"]
                == "Human"
            ).sum()
        ),

        "phosphorylation_annotated_records": int(
            audit[
                "analysis_phosphorylation_annotation"
            ].sum()
        ),

        "exact_or_contained_target_matches": int(
            exact_matches
        ),

        "records_sharing_4plus_aa_with_EBNA1": int(
            (
                audit["shared_length_ebna1"]
                >= MIN_SHARED_LENGTH
            ).sum()
        ),

        "records_sharing_4plus_aa_with_GLIALCAM": int(
            (
                audit["shared_length_glialcam"]
                >= MIN_SHARED_LENGTH
            ).sum()
        ),

        "sequence_column": mapping["sequence"],
        "outcome_column": mapping["outcome"],
        "host_column": mapping["host"],
        "source_organism_column": mapping[
            "source_organism"
        ],
        "modification_columns": "; ".join(
            modification_columns
        )
    }

    metadata = {

        "dataset": dataset_name,
        "filename": input_path.name,
        "sha256": calculate_sha256(input_path),
        "record_count": len(df),
        "column_mapping": mapping

    }

    print("\nPozitif kayıt:", summary["positive_records"])
    print("Negatif kayıt:", summary["negative_records"])
    print(
        "Fosforilasyon anotasyonlu kayıt:",
        summary["phosphorylation_annotated_records"]
    )

    return audit, summary, metadata


# ============================================================
# 14. ANA İŞLEM
# ============================================================

def main():

    print("=" * 55)
    print("IEDB B-CELL DATA ANALYSIS")
    print("=" * 55)

    prepare_directories()

    # Projede daha önce doğrulanan hedef dizileri oku.
    targets = {

        "ebna1": read_fasta(
            TARGET_FILES["ebna1"]
        ),

        "glialcam": read_fasta(
            TARGET_FILES["glialcam"]
        )

    }

    print("\nTarget sequences:")

    for name, sequence in targets.items():

        print(
            name.upper(),
            ":",
            sequence,
            f"({len(sequence)} aa)"
        )

    all_audits = []
    all_summaries = []
    all_metadata = {}

    # İki veri setini ayrı ayrı analiz et.
    for dataset_name, config in INPUTS.items():

        audit, summary, metadata = analyze_dataset(
            dataset_name,
            config,
            targets
        )

        all_audits.append(audit)
        all_summaries.append(summary)

        all_metadata[dataset_name] = metadata

    # ========================================================
    # 15. SONUÇ TABLOLARINI BİRLEŞTİR
    # ========================================================

    combined_audit = pd.concat(
        all_audits,
        ignore_index=True,
        sort=False
    )

    summary_df = pd.DataFrame(
        all_summaries
    )

    # En az 4 ardışık amino asit ortaklığı olan kayıtlar.
    matched_mask = (
        (
            combined_audit["shared_length_ebna1"]
            >= MIN_SHARED_LENGTH
        )
        |
        (
            combined_audit["shared_length_glialcam"]
            >= MIN_SHARED_LENGTH
        )
    )

    matched_records = combined_audit[
        matched_mask
    ].copy()

    # ========================================================
    # 16. CSV DOSYALARINI KAYDET
    # ========================================================

    summary_path = (
        TABLES / "iedb_ozet_bcell.csv"
    )

    audit_path = (
        TABLES / "iedb_kayit_denetime.csv"
    )

    matches_path = (
        TABLES / "iedb_eslesme_kayitlari.csv"
    )

    summary_df.to_csv(
        summary_path,
        index=False,
        encoding="utf-8-sig"
    )

    combined_audit.to_csv(
        audit_path,
        index=False,
        encoding="utf-8-sig"
    )

    matched_records.to_csv(
        matches_path,
        index=False,
        encoding="utf-8-sig"
    )

    # ========================================================
    # 17. JSON METADATA
    # ========================================================

    metadata = {

        "analysis": "IEDB B-cell assay analysis",

        "analysis_timestamp_utc": (
            datetime.now(timezone.utc).isoformat()
        ),

        "source": "Immune Epitope Database (IEDB)",

        "inputs": all_metadata,

        "parameters": {

            "minimum_shared_contiguous_residues": (
                MIN_SHARED_LENGTH
            ),

            "target_sequences": {
                name: sequence
                for name, sequence in targets.items()
            },

            "outcome_categories": [
                "Positive",
                "Negative",
                "Other / Unclassified",
                "Missing"
            ]

        },

        "outputs": {

            "summary": str(summary_path.relative_to(ROOT)),
            "audit": str(audit_path.relative_to(ROOT)),
            "matches": str(matches_path.relative_to(ROOT))

        },

        "interpretation_limits": [

            "Sequence similarity alone does not prove antibody cross-reactivity.",

            "A positive B-cell assay does not prove molecular mimicry.",

            "A missing IEDB record is not a negative assay result.",

            "Phosphorylation status is reported only when explicitly annotated.",

            "Shared short sequence segments are candidate matches, not biological proof."

        ]

    }

    metadata_path = (
        TABLES / "iedb_analiz_metadata.json"
    )

    with open(
        metadata_path,
        "w",
        encoding="utf-8"
    ) as file:

        json.dump(
            metadata,
            file,
            indent=4,
            ensure_ascii=False
        )

    # ========================================================
    # 18. TXT ANALİZ RAPORU
    # ========================================================

    report_path = (
        REPORTS / "iedb_bcell_analiz.txt"
    )

    lines = []

    lines.append("IEDB B-CELL ANALYSIS REPORT")
    lines.append("=" * 55)

    lines.append(
        "Analysis date (UTC): "
        + metadata["analysis_timestamp_utc"]
    )

    lines.append("")

    for summary in all_summaries:

        lines.append(
            f"DATASET: {summary['dataset']}"
        )

        lines.append("-" * 40)

        for key, value in summary.items():

            lines.append(
                f"{key}: {value}"
            )

        lines.append("")

    lines.append("SCIENTIFIC LIMITATIONS")
    lines.append("-" * 40)

    lines.append(
        "Sequence similarity alone does not establish "
        "molecular mimicry or cross-reactivity."
    )

    lines.append(
        "A positive B-cell assay is evidence for the "
        "reported assay outcome, not proof that antibodies "
        "cross-react with the second protein."
    )

    lines.append(
        "No database record means that no matching record "
        "was found in the exported query. It is not a "
        "negative experimental result."
    )

    lines.append(
        "Phosphorylation is considered annotated only when "
        "the exported modification text explicitly indicates it."
    )

    report_path.write_text(
        "\n".join(lines),
        encoding="utf-8"
    )

    # ========================================================
    # 19. SONUÇ
    # ========================================================

    print("\n" + "=" * 55)
    print("IEDB ANALYSIS COMPLETED")
    print("=" * 55)

    print("\nGenerated files:")

    for path in [
        summary_path,
        audit_path,
        matches_path,
        metadata_path,
        report_path
    ]:

        print(path.relative_to(ROOT))

    print("\nAll outputs generated successfully.")


if __name__ == "__main__":
    main()

