from pathlib import Path
from datetime import datetime, timezone
import json

import pandas as pd
import matplotlib.pyplot as plt

from Bio import Align
from Bio.Align import substitution_matrices
from Bio.SeqUtils.ProtParam import ProteinAnalysis


# =====================================================
# 1. DOSYA YOLLARI
# =====================================================

# Bu dosya src/02_hizalama.py konumunda olduğundan
# parents[1] proje ana klasörünü (repository root) verir.
ROOT = Path(__file__).resolve().parents[1]

RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"

REPORTS = ROOT / "results" / "reports"
TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"


def ensure_directory(folder: Path) -> None:
    """Klasör yoksa oluşturur; aynı yol bir dosyaysa açık hata verir."""
    if folder.exists() and not folder.is_dir():
        raise NotADirectoryError(
            f"Bu yol klasör değil, dosya: {folder}"
        )
    folder.mkdir(parents=True, exist_ok=True)


for folder in [RAW, PROCESSED, REPORTS, TABLES, FIGURES]:
    ensure_directory(folder)


# =====================================================
# 2. ANALİZ PARAMETRELERİ
# =====================================================

# Fizikokimyasal hesaplama parametreleri
PH = 7.4

# ProteinAnalysis(..., monoisotopic=False) ortalama molekül
# kütlesini hesaplar. Bu nedenle ortalama fosforilasyon
# kütle artışı kullanılır.
PHOSPHATE_AVERAGE_MASS_DA = 79.98

# Bu, proje kapsamında kullanılan yaklaşık bir varsayımdır.
# Deneysel ölçüm veya pSer376'ya özgü doğrulanmış yük değildir.
PHOSPHATE_CHARGE_ADJUSTMENT = -2.0

MASS_BASIS = "Average molecular mass (monoisotopic=False)"

# Yerel hizalama parametreleri
MATRIX_NAME = "PAM30"
GAP_OPEN = -9
GAP_EXTEND = -1

# Hedef epitopların beklenen uzunluğu
EXPECTED_EPITOPE_LENGTH = 20

# Ortak motif arama eşiği
MIN_SHARED_MOTIF_LENGTH = 4


# =====================================================
# 3. FASTA OKUMA FONKSİYONU
# =====================================================

def read_fasta(path: Path):
    """
    Tek kayıt içeren FASTA dosyasını okur.
    Başlık ve standart amino asit dizisini döndürür.
    """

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
            f"Tek FASTA kaydı bekleniyor: {path.name}. "
            f"Bulunan kayıt sayısı: {len(headers)}"
        )

    sequence = "".join(
        line.strip()
        for line in lines
        if line.strip() and not line.startswith(">")
    ).upper()

    valid_amino_acids = set("ACDEFGHIKLMNPQRSTVWY")

    if not sequence:
        raise ValueError(
            f"FASTA dizisi boş: {path.name}"
        )

    invalid_characters = set(sequence) - valid_amino_acids

    if invalid_characters:
        raise ValueError(
            f"Geçersiz amino asit karakteri(leri) "
            f"{path.name} dosyasında: "
            f"{sorted(invalid_characters)}"
        )

    return headers[0], sequence


# =====================================================
# 4. PROTEİN DİZİLERİNİ OKU VE DOĞRULA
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

# Epitop uzunluklarını doğrula.
sequences = {
    "EBNA1": ebna,
    "GLIALCAM_Ser376": glial_ser,
    "GLIALCAM_pSer376": glial_pser
}

for sample_name, sequence in sequences.items():
    if len(sequence) != EXPECTED_EPITOPE_LENGTH:
        raise ValueError(
            f"{sample_name} uzunluğu {EXPECTED_EPITOPE_LENGTH} aa olmalı; "
            f"bulunan uzunluk: {len(sequence)} aa."
        )

# GLIALCAM epitopu 370. pozisyondan başladığı için
# 376. amino asit, Python'un sıfır tabanlı indeksinde 6'dır.
SER376_ZERO_BASED_INDEX = 376 - 370

if glial_ser[SER376_ZERO_BASED_INDEX] != "S":
    raise ValueError(
        "GLIALCAM epitopunun 376. amino asidi serin (S) değil: "
        f"{glial_ser[SER376_ZERO_BASED_INDEX]}"
    )

# Standart FASTA gösteriminde fosforile serin için ayrı
# bir standart tek-harf kodu bulunmadığından diziler aynıdır.
if glial_pser != glial_ser:
    raise ValueError(
        "Ser376 ve pSer376 FASTA dizileri aynı olmalıdır. "
        "Fosforilasyon bilgisi ayrıca modellenmelidir."
    )

print("EBNA1:", ebna)
print("GLIALCAM Ser376:", glial_ser)
print("GLIALCAM pSer376:", glial_pser)
print("Bütün diziler 20 aa.")
print("Ser376 doğrulandı.")
print(
    "Not: pSer376 burada kimyasal olarak modellenen durumdur; "
    "bu kod fosforilasyonun biyolojik olarak gerçekleştiğini doğrulamaz."
)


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

alignments = aligner.align(ebna, glial_ser)

if len(alignments) == 0:
    raise RuntimeError(
        "PairwiseAligner bir hizalama sonucu döndürmedi."
    )

alignment = alignments[0]

# alignment.indices iki satırlı bir dizidir:
# ilk satır EBNA1, ikinci satır GLIALCAM dizisinin
# hizalama sütunlarındaki indekslerini gösterir.
# -1 değeri gap (boşluk) anlamına gelir.
indices = alignment.indices
alignment_length = indices.shape[1]

identities = 0
positives = 0
gaps = 0

aligned_query_positions = set()
aligned_subject_positions = set()

for column in range(alignment_length):

    query_position = int(indices[0, column])
    subject_position = int(indices[1, column])

    if query_position == -1 or subject_position == -1:
        gaps += 1
        continue

    aligned_query_positions.add(query_position)
    aligned_subject_positions.add(subject_position)

    if ebna[query_position] == glial_ser[subject_position]:
        identities += 1

    substitution_score = aligner.substitution_matrix[
        ebna[query_position],
        glial_ser[subject_position]
    ]

    if substitution_score > 0:
        positives += 1

# Kimlik yüzdesinin paydası hizalama sütun sayısıdır.
# Bu nedenle gap sütunu da hizalama uzunluğuna dahildir.
identity_percent = (
    identities / alignment_length * 100
    if alignment_length > 0 else 0.0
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

def find_shared_motifs(seq1, seq2, min_length=MIN_SHARED_MOTIF_LENGTH):
    """
    İki dizide de birebir bulunan ve en az min_length
    amino asitten oluşan kesintisiz motifleri bulur.

    Bu tarama biyolojik bağlanma veya çapraz reaksiyon
    kanıtı değildir; yalnızca dizi ortaklığı taramasıdır.
    """

    common = set()

    for length in range(
        min_length,
        min(len(seq1), len(seq2)) + 1
    ):

        for start in range(len(seq1) - length + 1):

            motif = seq1[start:start + length]

            if motif in seq2:
                common.add(motif)

    # Daha uzun bir motifin içinde yer alan kısa motifleri çıkar.
    maximal = [
        motif
        for motif in common
        if not any(
            motif != other and motif in other
            for other in common
        )
    ]

    return sorted(
        maximal,
        key=lambda motif: (-len(motif), motif)
    )


motifs = find_shared_motifs(ebna, glial_ser)

print("\nShared motifs:")

if motifs:
    for motif in motifs:
        print("-", motif)
else:
    print(
        f"{MIN_SHARED_MOTIF_LENGTH} veya daha uzun "
        "ortak motif bulunamadı."
    )


# =====================================================
# 7. FİZİKOKİMYASAL ANALİZ
# =====================================================

print("\n=== PHYSICOCHEMICAL ANALYSIS ===")


def calculate_properties(sequence, phosphorylated=False):
    """
    Bir peptidin fizikokimyasal özelliklerini hesaplar.

    GRAVY:
        Standart amino asit harf dizisinden hesaplanır.
        Fosforilasyon doğrudan modellenmez.

    Molecular weight:
        Biopython average molecular mass kullanılır.
        Fosforile durum için +79.98 Da varsayımsal
        kütle düzeltmesi eklenir.

    Net charge:
        Biopython ile pH 7.4'te tahmin edilir.
        Fosforile durum için -2.0 varsayımsal
        yük düzeltmesi eklenir.
    """

    # monoisotopic=False: ortalama molekül kütlesi.
    analysis = ProteinAnalysis(
        sequence,
        monoisotopic=False
    )

    # 1. GRAVY
    # PTM bilgisi standart dizi üzerinde doğrudan uygulanmaz.
    gravy = analysis.gravy()

    # 2. Fosforilasyondan önceki ortalama peptit kütlesi.
    base_mass = analysis.molecular_weight()

    # 3. Standart dizinin pH 7.4 için tahmini net yükü.
    base_charge = analysis.charge_at_pH(PH)

    # 4. Fosforilasyon düzeltmeleri.
    if phosphorylated:
        mass_shift = PHOSPHATE_AVERAGE_MASS_DA
        charge_shift = PHOSPHATE_CHARGE_ADJUSTMENT
    else:
        mass_shift = 0.0
        charge_shift = 0.0

    # 5. Nihai değerler.
    final_mass = base_mass + mass_shift
    final_charge = base_charge + charge_shift

    return {
        "GRAVY": gravy,
        "GRAVY_PTM_Status": (
            "Not directly modelled from standard sequence"
        ),
        "Molecular_Weight_Basis": MASS_BASIS,
        "Base_Molecular_Weight_Da": base_mass,
        "Phosphate_Mass_Shift_Da": mass_shift,
        "Molecular_Weight_Da": final_mass,
        "Base_Net_Charge_pH7_4": base_charge,
        "Phosphate_Charge_Adjustment": charge_shift,
        "Net_Charge_pH7_4": final_charge
    }


# =====================================================
# 8. ANALİZ ÖRNEKLERİ VE ÖZELLİKLERİN HESAPLANMASI
# =====================================================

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
        "Phosphorylated_Modelled": sample["phosphorylated"],
        **properties
    }

    # EBNA1 ile GLIALCAM arasındaki dizi hizalama
    # sonuçları, GLIALCAM'ın iki modifikasyon durumunda
    # da aynı standart amino asit dizisine dayandığından
    # GLIALCAM satırlarına eklenir.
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
    print("-" * 40)

    for key, value in properties.items():

        if isinstance(value, (int, float)):
            print(f"{key}: {value:.4f}")
        else:
            print(f"{key}: {value}")


# =====================================================
# 9. CSV TABLOSU OLUŞTUR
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
# 10. HİZALAMA RAPORU OLUŞTUR
# =====================================================

alignment_report_path = (
    REPORTS / "local_alignment_details.txt"
)

with open(
    alignment_report_path,
    "w",
    encoding="utf-8"
) as f:

    f.write("EBNA1 - GLIALCAM LOCAL ALIGNMENT\n")
    f.write("=" * 55 + "\n\n")

    f.write("Date UTC: ")
    f.write(datetime.now(timezone.utc).isoformat())
    f.write("\n\n")

    f.write("Algorithm: Smith-Waterman (local alignment)\n")
    f.write(f"Matrix: {MATRIX_NAME}\n")
    f.write(f"Gap opening: {GAP_OPEN}\n")
    f.write(f"Gap extension: {GAP_EXTEND}\n\n")

    f.write("EBNA1 sequence:\n")
    f.write(ebna + "\n\n")

    f.write("GLIALCAM sequence:\n")
    f.write(glial_ser + "\n\n")

    f.write("ALIGNMENT:\n")
    f.write(str(alignment) + "\n\n")

    f.write(f"Score: {alignment_score:.4f}\n")
    f.write(f"Alignment length: {alignment_length}\n")
    f.write(f"Identities: {identities}\n")
    f.write(f"Identity (%): {identity_percent:.2f}\n")
    f.write(f"Positives: {positives}\n")
    f.write(f"Gaps: {gaps}\n")
    f.write(f"Query coverage (%): {query_coverage:.2f}\n")
    f.write(
        f"Subject coverage (%): {subject_coverage:.2f}\n\n"
    )

    f.write("Shared motifs:\n")

    if motifs:
        for motif in motifs:
            f.write(f"- {motif}\n")
    else:
        f.write("No shared motif above the threshold.\n")

    f.write(
        "\nInterpretation note: sequence similarity alone "
        "does not establish molecular mimicry or antibody "
        "cross-reactivity.\n"
    )

print(
    "Alignment report saved:",
    alignment_report_path
)


# =====================================================
# 11. FİZİKOKİMYASAL ANALİZ RAPORU
# =====================================================

physical_report_path = (
    REPORTS / "fizikokimyasal_analiz.txt"
)

with open(
    physical_report_path,
    "w",
    encoding="utf-8"
) as f:

    f.write("PHYSICOCHEMICAL ANALYSIS REPORT\n")
    f.write("=" * 55 + "\n\n")

    f.write(
        "Analysis date (UTC): "
        + datetime.now(timezone.utc).isoformat()
        + "\n\n"
    )

    f.write(f"pH used for charge estimation: {PH}\n")
    f.write(f"Molecular mass basis: {MASS_BASIS}\n")
    f.write(
        "Phosphate average mass shift: "
        f"+{PHOSPHATE_AVERAGE_MASS_DA:.4f} Da\n"
    )
    f.write(
        "Phosphate charge adjustment assumption: "
        f"{PHOSPHATE_CHARGE_ADJUSTMENT:.4f}\n\n"
    )

    for row in rows:

        f.write(f"SAMPLE: {row['Sample']}\n")
        f.write("-" * 45 + "\n")

        f.write(f"Sequence: {row['Sequence']}\n")
        f.write(f"Length: {row['Length_aa']} aa\n")
        f.write(
            "Phosphorylation modelled: "
            f"{row['Phosphorylated_Modelled']}\n"
        )

        f.write(f"GRAVY: {row['GRAVY']:.4f}\n")
        f.write(
            f"GRAVY PTM status: {row['GRAVY_PTM_Status']}\n"
        )

        f.write(
            "Base molecular mass: "
            f"{row['Base_Molecular_Weight_Da']:.4f} Da\n"
        )
        f.write(
            "Applied phosphate mass shift: "
            f"{row['Phosphate_Mass_Shift_Da']:.4f} Da\n"
        )
        f.write(
            "Final molecular mass: "
            f"{row['Molecular_Weight_Da']:.4f} Da\n"
        )

        f.write(
            "Base estimated net charge at pH 7.4: "
            f"{row['Base_Net_Charge_pH7_4']:.4f}\n"
        )
        f.write(
            "Applied phosphate charge adjustment: "
            f"{row['Phosphate_Charge_Adjustment']:.4f}\n"
        )
        f.write(
            "Final estimated net charge at pH 7.4: "
            f"{row['Net_Charge_pH7_4']:.4f}\n\n"
        )

    f.write("SCIENTIFIC LIMITATIONS\n")
    f.write("-" * 45 + "\n")

    f.write(
        "1. GRAVY is calculated from the standard amino acid "
        "sequence. The phosphorylation modification is not "
        "directly represented in this calculation.\n"
    )

    f.write(
        "2. Molecular mass refers to the theoretical 20-aa "
        "peptide, not the full-length GLIALCAM protein.\n"
    )

    f.write(
        "3. The +79.98 Da correction is the average-mass "
        "phosphorylation shift used in this project.\n"
    )

    f.write(
        "4. The -2.0 charge correction is an approximate "
        "project assumption, not an experimental measurement "
        "or a site-specific pKa calculation.\n"
    )

    f.write(
        "5. These calculations do not model three-dimensional "
        "structure, solvent accessibility, or antibody binding.\n"
    )

    f.write(
        "6. The pSer376 sample is a modelled phosphorylation "
        "state. This script does not establish whether the "
        "residue is phosphorylated in a biological sample.\n"
    )

print(
    "Physicochemical report saved:",
    physical_report_path
)


# =====================================================
# 12. FİZİKOKİMYASAL KARŞILAŞTIRMA GRAFİĞİ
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
    1,
    3,
    figsize=(16, 5)
)

# GRAVY
axes[0].bar(labels, gravy_values)
axes[0].set_title("GRAVY")
axes[0].set_ylabel("Hydropathy index")
axes[0].tick_params(axis="x", rotation=25)
axes[0].axhline(0, linewidth=0.8)

# Average molecular weight
axes[1].bar(labels, mass_values)
axes[1].set_title("Average Molecular Weight")
axes[1].set_ylabel("Molecular weight (Da)")
axes[1].tick_params(axis="x", rotation=25)

# Estimated net charge
axes[2].bar(labels, charge_values)
axes[2].set_title("Estimated Net Charge")
axes[2].set_ylabel("Net charge at pH 7.4")
axes[2].tick_params(axis="x", rotation=25)
axes[2].axhline(0, linewidth=0.8)

fig.suptitle(
    "EBNA1 and GLIALCAM Physicochemical Comparison",
    fontsize=13
)

plt.tight_layout()

figure_path = (
    FIGURES / "fizikokimyasal_karsilastirma.png"
)

plt.savefig(
    figure_path,
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

print("Figure saved:", figure_path)


# =====================================================
# 13. ANALİZ METADATA
# =====================================================

physicochemical_results = {}

for row in rows:

    physicochemical_results[row["Sample"]] = {

        "sequence": row["Sequence"],

        "length_aa": row["Length_aa"],

        "phosphorylation_modelled": (
            row["Phosphorylated_Modelled"]
        ),

        "GRAVY": row["GRAVY"],

        "GRAVY_PTM_Status": row["GRAVY_PTM_Status"],

        "molecular_weight_basis": (
            row["Molecular_Weight_Basis"]
        ),

        "base_molecular_weight_Da": (
            row["Base_Molecular_Weight_Da"]
        ),

        "phosphate_mass_shift_Da": (
            row["Phosphate_Mass_Shift_Da"]
        ),

        "final_molecular_weight_Da": (
            row["Molecular_Weight_Da"]
        ),

        "base_net_charge_pH7_4": (
            row["Base_Net_Charge_pH7_4"]
        ),

        "phosphate_charge_adjustment": (
            row["Phosphate_Charge_Adjustment"]
        ),

        "final_net_charge_pH7_4": (
            row["Net_Charge_pH7_4"]
        )
    }


metadata = {

    "analysis": (
        "Local sequence alignment and physicochemical comparison"
    ),

    "timestamp_utc": datetime.now(timezone.utc).isoformat(),

    "input_files": {
        "EBNA1": "data/processed/EBNA1_386-405.fasta",
        "GLIALCAM_Ser376": (
            "data/processed/GLIALCAM_Ser376_370-389.fasta"
        ),
        "GLIALCAM_pSer376": (
            "data/processed/GLIALCAM_pSer376_370-389.fasta"
        )
    },

    "alignment_parameters": {
        "algorithm": "Smith-Waterman local alignment",
        "matrix": MATRIX_NAME,
        "gap_open": GAP_OPEN,
        "gap_extend": GAP_EXTEND
    },

    "physicochemical_parameters": {
        "pH": PH,
        "molecular_mass_basis": MASS_BASIS,
        "phosphate_average_mass_shift_Da": (
            PHOSPHATE_AVERAGE_MASS_DA
        ),
        "phosphate_charge_adjustment": (
            PHOSPHATE_CHARGE_ADJUSTMENT
        )
    },

    "scientific_assumptions_and_limitations": {
        "GRAVY_directly_models_phosphorylation": False,
        "phosphate_charge_adjustment_is_approximate": True,
        "mass_is_for_20aa_peptide_not_full_protein": True,
        "three_dimensional_structure_is_modelled": False,
        "antibody_cross_reactivity_is_established": False,
        "pSer376_is_a_modelled_state_not_verified_by_this_script": True
    },

    "physicochemical_results": physicochemical_results,

    "alignment_results": {
        "score": alignment_score,
        "length": alignment_length,
        "identities": identities,
        "identity_percent": identity_percent,
        "positives": positives,
        "gaps": gaps,
        "query_coverage_percent": query_coverage,
        "subject_coverage_percent": subject_coverage,
        "shared_motifs": motifs
    },

    "outputs": {
        "csv": "results/tables/hizalama_ve_ozellikler.csv",
        "metadata": "results/tables/hizalama_metadata.json",
        "alignment_report": (
            "results/reports/local_alignment_details.txt"
        ),
        "physicochemical_report": (
            "results/reports/fizikokimyasal_analiz.txt"
        ),
        "figure": (
            "results/figures/fizikokimyasal_karsilastirma.png"
        )
    }
}

metadata_path = TABLES / "hizalama_metadata.json"

with open(
    metadata_path,
    "w",
    encoding="utf-8"
) as f:

    json.dump(
        metadata,
        f,
        indent=4,
        ensure_ascii=False
    )

print("Metadata saved:", metadata_path)


# =====================================================
# 14. SONUÇ VE OLUŞTURULAN DOSYALAR
# =====================================================

print("\n" + "=" * 55)
print("ANALYSIS COMPLETED SUCCESSFULLY")
print("=" * 55)

print("\nGenerated files:")

generated_files = [
    csv_path,
    alignment_report_path,
    physical_report_path,
    figure_path,
    metadata_path
]

for path in generated_files:
    print(path.relative_to(ROOT))

print("\nAll outputs generated.")
