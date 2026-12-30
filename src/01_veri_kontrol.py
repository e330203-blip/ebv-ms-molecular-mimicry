
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json


# DOSYA YOLLARI

ROOT = Path(__file__).resolve().parents[1]

RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"

# processed klasörü zaten varsa korur.
PROCESSED.mkdir(parents=True, exist_ok=True)


# FASTA OKUMA

def read_fasta(path):

    if not path.exists():
        raise FileNotFoundError(f"Dosya bulunamadı: {path}")

    lines = path.read_text(encoding="utf-8").splitlines()

    headers = [x for x in lines if x.startswith(">")]

    if len(headers) != 1:
        raise ValueError(f"Tek FASTA kaydı bekleniyor: {path.name}")

    header = headers[0][1:]
    sequence = "".join(
        x.strip() for x in lines if x and not x.startswith(">")
    ).upper()

    valid = set("ACDEFGHIKLMNPQRSTVWYBXZJUO")

    if not sequence or set(sequence) - valid:
        raise ValueError(f"Geçersiz FASTA dizisi: {path.name}")

    return header, sequence


# FASTA YAZMA

def write_fasta(path, header, sequence):

    with open(path, "w", encoding="utf-8") as f:
        f.write(f">{header}\n")

        for i in range(0, len(sequence), 60):
            f.write(sequence[i:i+60] + "\n")


# SHA256

def sha256(path):

    h = hashlib.sha256()

    with open(path, "rb") as f:
        for block in iter(lambda: f.read(65536), b""):
            h.update(block)

    return h.hexdigest()


# ANA İŞLEM

def main():

    print("=== VERI KONTROLU BASLADI ===")

    # 1. Protein dizilerini oku

    ebna_header, ebna = read_fasta(
        RAW / "EBNA1_P03211.fasta"
    )

    glial_header, glial = read_fasta(
        RAW / "GLIALCAM_Q14CZ8.fasta"
    )

    # 2. Erişim numaralarını kontrol et

    if "P03211" not in ebna_header:
        raise ValueError("EBNA1 accession numarası yanlış!")

    if "Q14CZ8" not in glial_header:
        raise ValueError("GLIALCAM accession numarası yanlış!")

    # 3. Protein uzunluklarını doğrula

    assert len(ebna) == 641, (
        f"EBNA1 uzunluğu yanlış: {len(ebna)}"
    )

    assert len(glial) == 416, (
        f"GLIALCAM uzunluğu yanlış: {len(glial)}"
    )

    print("EBNA1:", len(ebna), "aa")
    print("GLIALCAM:", len(glial), "aa")

    # 4. EBNA1 epitopunu çıkar
    # Biyolojik konum: 386-405
    # Python indeksi: 385:405

    ebna_epitope = ebna[385:405]

    assert len(ebna_epitope) == 20

    write_fasta(
        PROCESSED / "EBNA1_386-405.fasta",
        "EBNA1_386-405_P03211",
        ebna_epitope
    )

    print("EBNA1 epitopu:", ebna_epitope)

    # 5. GLIALCAM epitopunu çıkar
    # Biyolojik konum: 370-389
    # Python indeksi: 369:389

    glial_epitope = glial[369:389]

    assert len(glial_epitope) == 20

    print("GLIALCAM epitopu:", glial_epitope)

    # 6. Ser376 kontrolü
    # Python indeksi: 375

    ser376 = glial[375]

    if ser376 != "S":
        raise ValueError(
            f"376. amino asit S değil: {ser376}"
        )

    print("376. amino asit:", ser376)
    print("Ser376 doğrulandı.")

    # 7. Ser376 FASTA dosyası

    write_fasta(
        PROCESSED / "GLIALCAM_Ser376_370-389.fasta",
        "GLIALCAM_Ser376_Q14CZ8",
        glial_epitope
    )

    # 8. pSer376 FASTA dosyası
    # Amino asit dizisi aynı kalır.
    # Fosforilasyon bilgisi ayrıca JSON'da tutulur.

    write_fasta(
        PROCESSED / "GLIALCAM_pSer376_370-389.fasta",
        "GLIALCAM_pSer376_Q14CZ8",
        glial_epitope
    )

    # 9. Fosforilasyon durumlarını JSON olarak kaydet

    states = {

        "GLIALCAM_Ser376": {
            "sequence": glial_epitope,
            "position": 376,
            "residue": "S",
            "phosphorylated": False
        },

        "GLIALCAM_pSer376": {
            "sequence": glial_epitope,
            "position": 376,
            "residue": "S",
            "phosphorylated": True,
            "modification": "Phosphorylation"
        }

    }

    with open(
        PROCESSED / "GLIALCAM_states.json",
        "w",
        encoding="utf-8"
    ) as f:

        json.dump(
            states,
            f,
            indent=4,
            ensure_ascii=False
        )

    # 10. PDB dosyasının varlığını kontrol et

    pdb_path = RAW / "7K7R.pdb"

    pdb_status = (
        "FOUND" if pdb_path.exists() and pdb_path.stat().st_size > 0
        else "NOT_FOUND"
    )

    # 11. Doğrulama raporu oluştur

    report = {

        "status": "SUCCESS",

        "timestamp_utc": datetime.now(
            timezone.utc
        ).isoformat(),

        "EBNA1": {
            "accession": "P03211",
            "length": len(ebna),
            "epitope_positions": "386-405",
            "epitope": ebna_epitope
        },

        "GLIALCAM": {
            "accession": "Q14CZ8",
            "length": len(glial),
            "epitope_positions": "370-389",
            "epitope": glial_epitope,
            "residue_376": ser376
        },

        "PTM_states": [
            "GLIALCAM_Ser376",
            "GLIALCAM_pSer376"
        ],

        "PDB_7K7R": {
            "status": pdb_status
        },

        "checks": {
            "EBNA1_length": True,
            "GLIALCAM_length": True,
            "EBNA1_epitope_length": True,
            "GLIALCAM_epitope_length": True,
            "GLIALCAM_Ser376": True
        }

    }

    with open(
        PROCESSED / "validation_report.json",
        "w",
        encoding="utf-8"
    ) as f:

        json.dump(
            report,
            f,
            indent=4,
            ensure_ascii=False
        )

    print("\n=== TAMAMLANDI ===")

    print("\nOluşturulan dosyalar:")

    for file in sorted(PROCESSED.iterdir()):
        print(file.name)

    print("\nTum veri kontrolleri basarili!")


if __name__ == "__main__":
    main()

PY
