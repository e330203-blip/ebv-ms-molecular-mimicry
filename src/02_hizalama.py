
from pathlib import Path
from datetime import datetime, timezone
import json
import sys

import pandas as pd
import matplotlib.pyplot as plt

from Bio import Align
from Bio.Align import substitution_matrices
from Bio.SeqUtils.ProtParam import ProteinAnalysis


# =====================================================
# 1. DOSYA YOLLARI
# =====================================================

ROOT = Path(__file__).resolve().parents[1]

PROCESSED = ROOT / "data" / "processed"

REPORTS = ROOT / "results" / "reports"
TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"

for folder in [REPORTS, TABLES, FIGURES]:
    if folder.exists() and not folder.is_dir():
        raise NotADirectoryError(
            f"Bu yol klasör değil, dosya: {folder}"
        )
    folder.mkdir(parents=True, exist_ok=True)


# =====================================================
# 2. PARAMETRELER
# =====================================================

PH = 7.4

PHOSPHATE_MASS = 79.9663

# Bu, proje kapsamında kullanılan yaklaşık
# fosforilasyon ek yükü varsayımıdır.
PHOSPHATE_CHARGE = -2.0

MATRIX_NAME = "PAM30"

GAP_OPEN = -9
GAP_EXTEND = -1


# =====================================================
# 3. FASTA OKUMA FONKSİYONU
# =====================================================

def read_fasta(path):

    if not path.exists():
        raise FileNotFoundError(
            f"FASTA dosyası bulunamadı: {path}"
        )

    lines = path.read_text(
        encoding="utf-8"
    ).splitlines()

    headers = [
        line[1:].strip()
        for line in lines
        if line.startswith(">")
    ]

    if len(headers) != 1:
        raise ValueError(
            f"Tek FASTA kaydı bekleniyor: {path.name}"
        )

    sequence = "".join(
        line.strip()
        for line in lines
        if line.strip() and not line.startswith(">")
    ).upper()

    valid = set("ACDEFGHIKLMNPQRSTVWY")

    if not sequence:
        raise ValueError(
            f"Boş amino asit dizisi: {path.name}"
        )

    if set(sequence) - valid:
        raise ValueError(
            f"Geçersiz amino asit karakteri: {path.name}"
        )

    return headers[0], sequence


# =====================================================
# 4. PROTEİN DİZİLERİNİ OKU
# =====================================================

print("\n=== SEQUENCE ANALYSIS ===")

ebna_header, ebna = read_fasta(
    PROCESSED / "EBNA1_386-405.fasta"
)

ser_header, glial_ser = read_fasta(
    PROCESSED / "GLIALCAM_Ser376_370-389.fasta"
)

pser_header, glial_pser = read_fasta(
    PROCESSED / "GLIALCAM_pSer376_370-389.fasta"
)

# Epitop uzunluklarını kontrol et.

assert len(ebna) == 20
assert len(glial_ser) == 20
assert len(glial_pser) == 20

# Ser376 konumunu kontrol et.
# Epitop 370. amino asitten başladığı için
# Ser376, sıfır tabanlı 6. indekstedir.

assert glial_ser[6] == "S", (
    "GLIALCAM epitopunun 376. amino asidi S değil!"
)

assert glial_pser == glial_ser, (
    "Ser376 ve pSer376 dizileri aynı olmalıdır."
)

print("EBNA1:", ebna)
print("GLIALCAM Ser376:", glial_ser)
print("GLIALCAM pSer376:", glial_pser)

print("Bütün diziler 20 aa.")
print("Ser376 doğrulandı.")


# =====================================================
# 5. SMITH-WATERMAN LOKAL HİZALAMA
# =====================================================

print("\n=== LOCAL ALIGNMENT ===")

aligner = Align.PairwiseAligner()

aligner.mode = "local"

aligner.substitution_matrix = (
    substitution_matrices.load(MATRIX_NAME)
)

aligner.open_gap_score = GAP_OPEN
aligner.extend_gap_score = GAP_EXTEND

alignment = aligner.align(
    ebna,
    glial_ser
)[0]

# Hizalamanın indeks matrisi:
# -1 değeri boşluğu (gap) ifade eder.

indices = alignment.indices

alignment_length = indices.shape[1]

identities = 0
positives = 0
gaps = 0

aligned_query_positions = set()
aligned_subject_positions = set()

for column in range(alignment_length):

    q = int(indices[0, column])
    s = int(indices[1, column])

    if q == -1 or s == -1:
        gaps += 1
        continue

    aligned_query_positions.add(q)
    aligned_subject_positions.add(s)

    if ebna[q] == glial_ser[s]:
        identities += 1

    substitution_score = (
        aligner.substitution_matrix[
            ebna[q], glial_ser[s]
        ]
    )

    if substitution_score > 0:
        positives += 1


identity_percent = (
    identities / alignment_length * 100
    if alignment_length else 0
)

query_coverage = (
    len(aligned_query_positions) / len(ebna) * 100
)

subject_coverage = (
    len(aligned_subject_positions) / len(glial_ser) * 100
)

alignment_score = float(alignment.score)


print("\nAlignment score:", alignment_score)
print("Alignment length:", alignment_length)
print("Identities:", identities)
print("Identity (%):", round(identity_percent, 2))
print("Positives:", positives)
print("Gaps:", gaps)
print("Query coverage (%):", round(query_coverage, 2))
print("Subject coverage (%):", round(subject_coverage, 2))


# =====================================================
# 6. ORTAK MOTİFLERİ BUL
# =====================================================

def find_shared_motifs(seq1, seq2, min_length=4):

    common = set()

    for length in range(min_length, min(len(seq1), len(seq2)) + 1):

        for start in range(len(seq1) - length + 1):

            motif = seq1[start:start + length]

            if motif in seq2:
                common.add(motif)

    # Daha uzun bir motifin içinde bulunan
    # kısa motifleri sonuç listesinden çıkar.

    maximal = [
        motif for motif in common
        if not any(
            motif != other and motif in other
            for other in common
        )
    ]

    return sorted(
        maximal,
        key=lambda x: (-len(x), x)
    )


motifs = find_shared_motifs(ebna, glial_ser)

print("\nShared motifs:")

if motifs:
    for motif in motifs:
        print("-", motif)
else:
    print("4 veya daha uzun ortak motif bulunamadı.")


# =====================================================
# 7. FİZİKOKİMYASAL ANALİZ
# =====================================================

print("\n=== PHYSICOCHEMICAL ANALYSIS ===")


def calculate_properties(sequence, phosphorylated=False):

    analysis = ProteinAnalysis(sequence)

    # Standart amino asit dizisinin GRAVY değeri.
    gravy = analysis.gravy()

    # Standart dizinin molekül kütlesi.
    molecular_weight = analysis.molecular_weight()

    # pH 7.4 için yaklaşık net yük.
    net_charge = analysis.charge_at_pH(PH)

    if phosphorylated:

        molecular_weight += PHOSPHATE_MASS

        # Proje kapsamında kullanılan yaklaşık
        # fosfat ek yükü varsayımı.
        net_charge += PHOSPHATE_CHARGE

    return {
        "GRAVY": gravy,
        "Molecular_Weight_Da": molecular_weight,
        "Net_Charge_pH7_4": net_charge
    }


samples = {
    "EBNA1": {
        "sequence": ebna,
        "phosphorylated": False
    },

    "GLIALCAM_Ser376": {
        "sequence": glial_ser,
        "phosphorylated": False
    },

    "GLIALCAM_pSer376": {
        "sequence": glial_pser,
        "phosphorylated": True
    }
}


rows = []

for name, sample in samples.items():

    sequence = sample["sequence"]

    properties = calculate_properties(
        sequence,
        sample["phosphorylated"]
    )

    row = {
        "Sample": name,
        "Sequence": sequence,
        "Length_aa": len(sequence),
        "Phosphorylated": sample["phosphorylated"],
        **properties
    }

    # EBNA1 ile GLIALCAM hizalama sonuçları.
    if name != "EBNA1":

        row.update({
            "Alignment_Score": alignment_score,
            "Alignment_Length": alignment_length,
            "Identities": identities,
            "Identity_Percent": round(identity_percent, 2),
            "Positives": positives,
            "Gaps": gaps,
            "Query_Coverage_Percent": round(query_coverage, 2),
            "Subject_Coverage_Percent": round(subject_coverage, 2)
        })

    else:

        row.update({
            "Alignment_Score": None,
            "Alignment_Length": None,
            "Identities": None,
            "Identity_Percent": None,
            "Positives": None,
            "Gaps": None,
            "Query_Coverage_Percent": None,
            "Subject_Coverage_Percent": None
        })

    rows.append(row)

    print("\n", name)

    for key, value in properties.items():
        print(key, ":", round(value, 4))


# =====================================================
# 8. CSV TABLOSU OLUŞTUR
# =====================================================

df = pd.DataFrame(rows)

csv_path = TABLES / "hizalama_ve_ozellikler.csv"

df.to_csv(
    csv_path,
    index=False,
    encoding="utf-8-sig"
)

print("\nCSV kaydedildi:", csv_path)


# =====================================================
# 9. HİZALAMA RAPORU OLUŞTUR
# =====================================================

report_path = REPORTS / "local_alignment_details.txt"

with open(report_path, "w", encoding="utf-8") as f:

    f.write("EBNA1 - GLIALCAM LOCAL ALIGNMENT\n")
    f.write("=" * 50 + "\n\n")

    f.write("Date UTC: ")
    f.write(datetime.now(timezone.utc).isoformat())
    f.write("\n\n")

    f.write("Algorithm: Smith-Waterman\n")
    f.write(f"Matrix: {MATRIX_NAME}\n")
    f.write(f"Gap opening: {GAP_OPEN}\n")
    f.write(f"Gap extension: {GAP_EXTEND}\n\n")

    f.write("EBNA1 sequence:\n")
    f.write(ebna + "\n\n")

    f.write("GLIALCAM sequence:\n")
    f.write(glial_ser + "\n\n")

    f.write("ALIGNMENT:\n")
    f.write(str(alignment) + "\n\n")

    f.write(f"Score: {alignment_score}\n")
    f.write(f"Alignment length: {alignment_length}\n")
    f.write(f"Identities: {identities}\n")
    f.write(f"Identity (%): {identity_percent:.2f}\n")
    f.write(f"Positives: {positives}\n")
    f.write(f"Gaps: {gaps}\n")
    f.write(f"Query coverage (%): {query_coverage:.2f}\n")
    f.write(f"Subject coverage (%): {subject_coverage:.2f}\n\n")

    f.write("Shared motifs:\n")

    for motif in motifs:
        f.write(f"- {motif}\n")

print("Alignment report saved:", report_path)


# =====================================================
# 10. FİZİKOKİMYASAL KARŞILAŞTIRMA GRAFİĞİ
# =====================================================

print("\n=== CREATING FIGURE ===")

labels = [
    "EBNA1",
    "GLIALCAM Ser376",
    "GLIALCAM pSer376"
]

gravy_values = [
    row["GRAVY"] for row in rows
]

mass_values = [
    row["Molecular_Weight_Da"] for row in rows
]

charge_values = [
    row["Net_Charge_pH7_4"] for row in rows
]

fig, axes = plt.subplots(
    1, 3,
    figsize=(16, 5)
)

# GRAVY

axes[0].bar(labels, gravy_values)

axes[0].set_title("GRAVY")
axes[0].set_ylabel("Hydropathy index")
axes[0].tick_params(axis="x", rotation=25)

# Molecular weight

axes[1].bar(labels, mass_values)

axes[1].set_title("Molecular Weight")
axes[1].set_ylabel("Molecular weight (Da)")
axes[1].tick_params(axis="x", rotation=25)

# Net charge

axes[2].bar(labels, charge_values)

axes[2].set_title("Estimated Net Charge")
axes[2].set_ylabel("Net charge at pH 7.4")
axes[2].tick_params(axis="x", rotation=25)

fig.suptitle(
    "EBNA1 and GLIALCAM Physicochemical Comparison",
    fontsize=13
)

plt.tight_layout()

figure_path = FIGURES / "fizikokimyasal_karsilastirma.png"

plt.savefig(
    figure_path,
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

print("Figure saved:", figure_path)


# =====================================================
# 11. ANALİZ METADATA
# =====================================================

metadata = {
    "analysis": "Local sequence alignment and physicochemical comparison",
    "timestamp_utc": datetime.now(timezone.utc).isoformat(),
    "algorithm": "Smith-Waterman",
    "matrix": MATRIX_NAME,
    "gap_open": GAP_OPEN,
    "gap_extend": GAP_EXTEND,
    "pH": PH,
    "phosphate_mass_addition_Da": PHOSPHATE_MASS,
    "phosphate_charge_assumption": PHOSPHATE_CHARGE,
    "note": (
        "GRAVY is calculated from the unmodified amino acid sequence. "
        "Phosphorylation is not directly modelled in GRAVY. "
        "The phosphate charge correction is an approximate project assumption."
    ),
    "alignment": {
        "score": alignment_score,
        "length": alignment_length,
        "identities": identities,
        "identity_percent": identity_percent,
        "positives": positives,
        "gaps": gaps,
        "query_coverage_percent": query_coverage,
        "subject_coverage_percent": subject_coverage,
        "shared_motifs": motifs
    }
}

metadata_path = TABLES / "hizalama_metadata.json"

with open(metadata_path, "w", encoding="utf-8") as f:
    json.dump(
        metadata,
        f,
        indent=4,
        ensure_ascii=False
    )


# =====================================================
# 12. SONUÇ
# =====================================================

print("\n" + "=" * 50)
print("ANALYSIS COMPLETED SUCCESSFULLY")
print("=" * 50)

print("\nGenerated files:")

for path in [
    csv_path,
    report_path,
    figure_path,
    metadata_path
]:
    print(path.relative_to(ROOT))

print("\nAll outputs generated.")
