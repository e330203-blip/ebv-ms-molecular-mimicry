# arayuz dosyasi
from __future__ import annotations

from pathlib import Path
import json

import pandas as pd
import streamlit as st


# Streamlit page configuration must be set before other UI commands.
st.set_page_config(
    page_title="EBNA1–GLIALCAM Research Prototype",
    page_icon="🧬",
    layout="wide",
)


# ============================================================
# 1. ROOT-RELATIVE PATHS
# ============================================================

# app.py is stored in src/app.py, so parents[1] is repository root.
ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
TABLES = RESULTS / "tables"
REPORTS = RESULTS / "reports"
FIGURES = RESULTS / "figures"

PHYSICOCHEM_CSV = TABLES / "hizalama_ve_ozellikler.csv"
EVIDENCE_CSV = TABLES / "kanit_matrisi.csv"
ALIGNMENT_REPORT = REPORTS / "local_alignment_details.txt"
PHYSICAL_REPORT = REPORTS / "fizikokimyasal_analiz.txt"
STRUCTURE_REPORT = REPORTS / "yapi_ozet.json"
EVIDENCE_JSON = REPORTS / "kanit_matrisi.json"
NEGATIVE_CONTROL_JSON = REPORTS / "negative_kontrol.json"
IEDB_SUMMARY_CSV = TABLES / "iedb_ozet_bcell.csv"
IEDB_AUDIT_CSV = TABLES / "iedb_kayit_denetime.csv"


# ============================================================
# 2. CACHED FILE READERS
# ============================================================

@st.cache_data(show_spinner=False)
def load_csv(path_text: str) -> pd.DataFrame:
    path = Path(path_text)
    if not path.exists():
        return pd.DataFrame()
    return pd.read_csv(path)


@st.cache_data(show_spinner=False)
def load_json(path_text: str) -> dict:
    path = Path(path_text)
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def read_text(path: Path) -> str:
    if not path.exists():
        return ""
    return path.read_text(encoding="utf-8")


def show_download(label: str, path: Path, mime: str, file_name: str):
    if path.exists():
        st.download_button(
            label=label,
            data=path.read_bytes(),
            file_name=file_name,
            mime=mime,
            use_container_width=True,
        )
    else:
        st.caption(f"Henüz oluşturulmadı: {path.relative_to(ROOT)}")


# ============================================================
# 3. PAGE TITLE
# ============================================================

st.title("EBNA1–GLIALCAM Molecular Mimicry Research Prototype")
st.caption(
    "Computational research prototype | Sequence · IEDB B-cell · PTM · 3D structure"
)

st.info(
    "Bu uygulama bilimsel araştırma prototipidir; tıbbi tanı, kişisel risk değerlendirmesi "
    "veya klinik karar aracı değildir."
)


# ============================================================
# 4. LOAD GENERATED DATA
# ============================================================

phys_df = load_csv(str(PHYSICOCHEM_CSV))
evidence_df = load_csv(str(EVIDENCE_CSV))
evidence_json = load_json(str(EVIDENCE_JSON))
structure_json = load_json(str(STRUCTURE_REPORT))
negative_json = load_json(str(NEGATIVE_CONTROL_JSON))

if phys_df.empty:
    st.warning(
        "Fizikokimyasal sonuç dosyası bulunamadı. "
        "Önce Codespaces terminalinde `python src/pipeline.py` çalıştırın."
    )


# ============================================================
# 5. SIDEBAR CONTROLS
# ============================================================

st.sidebar.header("Görüntüleme ayarları")
show_phosphorylated = st.sidebar.toggle(
    "GLIALCAM pSer376 modelini göster",
    value=True,
    help="Kapalıysa Ser376; açıksa pSer376 hesaplama varsayımı gösterilir.",
)

selected_glialcam = (
    "GLIALCAM_pSer376" if show_phosphorylated
    else "GLIALCAM_Ser376"
)

st.sidebar.markdown("---")
st.sidebar.caption("Hesaplanan pSer376 değerleri model varsayımlarıdır.")


# ============================================================
# 6. SECTION 1 — ALIGNMENT SUMMARY
# ============================================================

st.header("1. Dizi hizalama sonucu")

alignment_text = read_text(ALIGNMENT_REPORT)
if alignment_text:
    st.code(alignment_text, language="text")
else:
    st.warning("Hizalama raporu henüz oluşturulmamış.")


# ============================================================
# 7. SECTION 2 — FOUR-LAYER EVIDENCE MATRIX
# ============================================================

st.header("2. Dört katmanlı kanıt matrisi")

if not evidence_df.empty:
    display_columns = [
        col for col in ["Layer", "Evidence_Type", "Status", "Interpretation"]
        if col in evidence_df.columns
    ]
    st.dataframe(
        evidence_df[display_columns],
        use_container_width=True,
        hide_index=True,
    )

    with st.expander("Katmanların ayrıntılarını incele"):
        for layer in evidence_json.get("evidence_layers", []):
            st.subheader(layer.get("layer", "Evidence layer"))
            st.write("**Durum:**", layer.get("status", "Not available"))
            st.write(layer.get("interpretation", ""))
            st.write("**Gözlem:**")
            st.json(layer.get("observation", {}))
            st.write("**Sınırlılıklar:**")
            for limitation in layer.get("limitations", []):
                st.markdown(f"- {limitation}")
else:
    st.warning(
        "Kanıt matrisi bulunamadı. `python src/pipeline.py` komutuyla üretin."
    )


# ============================================================
# 8. SECTION 3 — PHYSICOCHEMICAL RESULTS AND TOGGLE
# ============================================================

st.header("3. Fizikokimyasal karşılaştırma")

if not phys_df.empty and "Sample" in phys_df.columns:
    chosen_names = ["EBNA1", selected_glialcam]
    selected_df = phys_df[phys_df["Sample"].isin(chosen_names)].copy()

    if not selected_df.empty:
        selected_df["Displayed_Sample"] = selected_df["Sample"].replace({
            "GLIALCAM_Ser376": "GLIALCAM Ser376",
            "GLIALCAM_pSer376": "GLIALCAM pSer376 (model)",
        })

        tab_gravy, tab_mass, tab_charge, tab_table = st.tabs([
            "GRAVY", "Molecular weight", "Net charge", "Data table"
        ])

        with tab_gravy:
            st.caption(
                "GRAVY standart amino asit dizisinden hesaplanır; fosforilasyon doğrudan modellenmez."
            )
            gravy_chart = selected_df.set_index("Displayed_Sample")[["GRAVY"]]
            st.bar_chart(gravy_chart)

        with tab_mass:
            st.caption(
                "Ortalama molekül kütlesi. pSer376 için projede +79.98 Da düzeltmesi kullanılmıştır."
            )
            mass_chart = selected_df.set_index("Displayed_Sample")[["Molecular_Weight_Da"]]
            st.bar_chart(mass_chart)

        with tab_charge:
            st.caption(
                "pH 7.4 tahmini; pSer376 satırındaki -2.0 yük katkısı proje varsayımıdır."
            )
            charge_chart = selected_df.set_index("Displayed_Sample")[["Net_Charge_pH7_4"]]
            st.bar_chart(charge_chart)

        with tab_table:
            wanted = [
                "Sample", "Length_aa", "GRAVY",
                "Base_Molecular_Weight_Da", "Phosphate_Mass_Shift_Da",
                "Molecular_Weight_Da", "Base_Net_Charge_pH7_4",
                "Phosphate_Charge_Adjustment", "Net_Charge_pH7_4",
            ]
            present = [col for col in wanted if col in selected_df.columns]
            st.dataframe(selected_df[present], use_container_width=True, hide_index=True)
else:
    st.warning("Fizikokimyasal CSV bulunamadı.")

physical_text = read_text(PHYSICAL_REPORT)
if physical_text:
    with st.expander("Fizikokimyasal yöntem ve sınırlılıklar raporu"):
        st.code(physical_text, language="text")


# ============================================================
# 9. SECTION 4 — STRUCTURE IMAGES AND RCSB LINKS
# ============================================================

st.header("4. Deneysel 3B yapı görselleri")
st.caption(
    "Görseller RCSB Mol* üzerinden manuel alınan ekran görüntüleridir. "
    "Yapı raporundaki koordinat analizi ayrı bir çıktıdır."
)

structure_images = [
    ("7K7R — genel görünüm", FIGURES / "7K7R_genel.png"),
    ("7K7R — bağlanma cebi", FIGURES / "7K7R_baglanma_cebi.png"),
    ("7UQC — genel görünüm", FIGURES / "7UQC_genel.png"),
    ("7UQC — fosforilasyon cebi", FIGURES / "7UQC_baglanma_cebi.png"),
]

for start in range(0, len(structure_images), 2):
    columns = st.columns(2)
    for col, (label, image_path) in zip(columns, structure_images[start:start + 2]):
        with col:
            st.subheader(label)
            if image_path.exists():
                st.image(str(image_path), use_container_width=True)
            else:
                st.info(f"Ekran görüntüsü henüz eklenmedi: {image_path.name}")

link_columns = st.columns(2)
with link_columns[0]:
    st.link_button(
        "RCSB Mol* — 7K7R (EBNA1-Fab)",
        "https://www.rcsb.org/3d-view/7K7R",
        use_container_width=True,
    )
with link_columns[1]:
    st.link_button(
        "RCSB Mol* — 7UQC (pGLIALCAM-Fab)",
        "https://www.rcsb.org/3d-view/7UQC",
        use_container_width=True,
    )

if structure_json:
    with st.expander("3B yapı JSON özetini görüntüle"):
        st.json(structure_json)


# ============================================================
# 10. SECTION 5 — NEGATIVE CONTROL
# ============================================================

st.header("5. Negatif kontrol")
if negative_json:
    control_status = "PASS" if negative_json.get("passed") else "REVIEW"
    st.metric("EBNA1(1–20) sequence-region control", control_status)
    st.write("Kontrol dizisi:", negative_json.get("control_sequence", ""))
    st.write("En uzun ortak kesintisiz motif:", negative_json.get("longest_exact_shared_segment", ""))
    st.write("Hizalama:")
    st.json(negative_json.get("alignment", {}))
    st.caption(negative_json.get("interpretation", ""))
else:
    st.warning("Negatif kontrol raporu henüz oluşturulmamış.")


# ============================================================
# 11. SECTION 6 — DOWNLOAD REPORTS
# ============================================================

st.header("6. Raporları indir")
cols = st.columns(3)
with cols[0]:
    show_download("Kanıt matrisi CSV", EVIDENCE_CSV, "text/csv", "kanit_matrisi.csv")
    show_download("Hizalama CSV", PHYSICOCHEM_CSV, "text/csv", "hizalama_ve_ozellikler.csv")
with cols[1]:
    show_download("Kanıt matrisi JSON", EVIDENCE_JSON, "application/json", "kanit_matrisi.json")
    show_download("3B yapı JSON", STRUCTURE_REPORT, "application/json", "yapi_ozet.json")
with cols[2]:
    show_download("Hizalama TXT", ALIGNMENT_REPORT, "text/plain", "local_alignment_details.txt")
    show_download("Fizikokimyasal TXT", PHYSICAL_REPORT, "text/plain", "fizikokimyasal_analiz.txt")
    show_download("IEDB özeti CSV", IEDB_SUMMARY_CSV, "text/csv", "iedb_ozet_bcell.csv")
    show_download("IEDB denetim CSV", IEDB_AUDIT_CSV, "text/csv", "iedb_kayit_denetime.csv")

st.markdown("---")
st.caption(
    "Yeni analiz çıktıları üretmek için depo kök dizininde `python src/pipeline.py` çalıştırın; "
    "ardından dosyaları GitHub'a commit/push edin."
)
