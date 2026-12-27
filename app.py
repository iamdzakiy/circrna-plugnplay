import os
import json
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from src.circrna_pnp.api import controls as controls_table
from src.circrna_pnp.rubric_v21 import (
    MAX_CIRCLE_NT,
    evaluate_construct,
    get_chassis_presets,
    load_antigen_library,
    plug_and_play_budget,
    reverse_translate,
)
from src.circrna_pnp.viz import budget_figure, circular_map, linear_map


@st.cache_data(show_spinner=False)
def cached_controls() -> list:
    return controls_table()


@st.cache_data(show_spinner=False)
def cached_budget(chassis: str) -> dict:
    return plug_and_play_budget(chassis)


st.set_page_config(
    page_title="circRNA Plug-and-Play Platform (CIRC v2.1)",
    page_icon="🧬",
    layout="wide",
)

st.title("🧬 Platform Vaksin circRNA Plug-and-Play (CIRC 1-Intron · Rubrik v2.1)")
st.caption(
    "Pilih antigen dari pustaka atau masukkan sekuens DNA/Protein bebas → evaluasi otomatis GO / NO-GO (tanpa syarat Tipe IIS) → "
    "benchmark melawan kontrol positif terbukti sirkular & kontrol negatif → ekspor primer Gibson Assembly & validasi in vitro."
)

antigen_lib = load_antigen_library()
lib_by_name = {f'{x["name"]} [{x["category"]}]': x for x in antigen_lib}
chassis_presets = get_chassis_presets()

# --- SIDEBAR: KONFIGURASI CHASSIS & INPUT ---
with st.sidebar:
    st.header("⚙️ 1. Pengaturan Chassis CIRC")
    chassis_choice = st.selectbox("Pilih Varian Chassis (1 Intron Anabaena + IRES pUC57_IRES_HBc)", list(chassis_presets.keys()))

    st.header("🧪 2. Pilih / Masukkan Antigen")
    mode = st.radio("Sumber Antigen", ["Pilih dari Pustaka", "Input Custom (DNA / Protein / FASTA)"])

    if mode.startswith("Pilih"):
        selected_label = st.selectbox("Antigen Pustaka", list(lib_by_name.keys()))
        item = lib_by_name[selected_label]
        st.info(item["description"])
        antigen_name = item["id"]
        if item["seq_type"] == "DNA":
            orf_dna = item["sequence"]
        else:
            orf_dna = reverse_translate(item["sequence"])
            st.caption(f"Auto reverse-translate (kodon manusia): {len(orf_dna)} nt")
    else:
        antigen_name = st.text_input("Nama Antigen Custom", value="My_Antigen")
        uploaded = st.file_uploader("Upload FASTA (opsional)", type=["fa", "fasta", "txt"])
        seq_fmt = st.radio("Tipe Sekuens", ["Protein (Asam Amino)", "DNA (ORF ATG...Stop)"])
        default_text = ""
        if uploaded is not None:
            raw_lines = uploaded.read().decode("utf-8", errors="ignore").splitlines()
            default_text = "".join(l.strip() for l in raw_lines if not l.startswith(">"))
        raw_input = st.text_area("Paste Sekuens di sini", value=default_text, height=130)
        orf_dna = reverse_translate(raw_input) if seq_fmt.startswith("Protein") else raw_input

    run_single = st.button("🚀 Evaluasi GO / NO-GO", type="primary", use_container_width=True)

if not orf_dna.strip():
    st.warning("Silakan pilih antigen dari pustaka atau paste sekuens terlebih dahulu.")
    st.stop()

res = evaluate_construct(antigen_name, orf_dna, chassis_name=chassis_choice)

# --- TABS UTAMA ---
tab_single, tab_ctrl, tab_batch, tab_gibson, tab_lab = st.tabs([
    "🎯 Uji Antigen Tunggal",
    "✅ Kontrol & Validasi Rubrik",
    "📊 Uji Batch Multi-Antigen (Plug-and-Play Matrix)",
    "🧬 Primer Gibson Assembly & Validasi In Vitro",
    "🧫 Panduan Validasi Lab (2 Bulan)",
])

# ================= TAB 1: SINGLE ANTIGEN =================
with tab_single:
    c1, c2, c3, c4 = st.columns(4)
    icon = {"GO": "🟢", "GO-BERSYARAT": "🟡", "NO-GO": "🔴"}[res.verdict]
    c1.metric("Putusan Rubrik v2.1", f"{icon} {res.verdict}")
    c2.metric("Skor Komposit", f"{res.composite_score:.3f}", delta=f"{res.composite_score - 0.70:+.3f} vs GO (0,70)")
    c3.metric("Panjang Lingkaran", f"{res.circle_len} nt", delta=f"ORF {res.orf_len} nt · Prekursor {res.precursor_len} nt")
    c4.metric("Design Lock SHA-256", res.sha256_lock)

    if not res.used_viennarna:
        st.info("ℹ️ Mode ringan: `ViennaRNA` tidak terpasang di server ini, sehingga nilai struktur memakai estimasi deterministik. Pasang `ViennaRNA` di environment lokal/conda untuk lipatan MFE penuh.")

    if res.failed_gates:
        st.error(f"❌ Ditolak oleh syarat mutlak: {', '.join(res.failed_gates)}")

    colL, colR = st.columns([1.3, 1])
    with colL:
        st.subheader("Antigen uji dibanding kontrol (dihitung ulang)")
        ctr = cached_controls()
        df_b = pd.DataFrame(
            [{"name": f"⭐ {res.antigen_name} (uji)", "role": "Antigen uji", "score": res.composite_score, "verdict": res.verdict}]
            + [{"name": c["name"], "role": c["role"], "score": c["score"], "verdict": c["verdict"]} for c in ctr]
        )
        fig_bar = px.bar(
            df_b, x="score", y="name", color="role", orientation="h", text="verdict",
            color_discrete_map={"Antigen uji": "#0072B2", "Kontrol Positif": "#009E73", "Kontrol Negatif": "#D55E00"},
            range_x=[0, 1.05], labels={"score": "Skor komposit", "name": ""},
        )
        fig_bar.add_vline(x=0.70, line_dash="dash", line_color="#009E73", annotation_text="GO (0,70)")
        fig_bar.add_vline(x=0.55, line_dash="dot", line_color="#E69F00", annotation_text="bersyarat (0,55)")
        fig_bar.update_layout(yaxis={"categoryorder": "total ascending"}, height=420, margin=dict(l=10, r=10, t=20, b=10))
        st.plotly_chart(fig_bar, use_container_width=True)
        st.caption("Keputusan ditentukan oleh gerbang keras; skor hanya meranking konstruk yang lolos. Kontrol negatif boleh berskor tinggi karena cacatnya ditangkap gerbang.")

    with colR:
        st.subheader("Profil Subskor (8 Kriteria Rubrik v2.1)")
        cats = list(res.subscores.keys())
        vals = list(res.subscores.values())
        fig_rad = go.Figure(data=go.Scatterpolar(r=vals + [vals[0]], theta=cats + [cats[0]], fill="toself", line_color="#0072B2"))
        fig_rad.update_layout(polar=dict(radialaxis=dict(visible=True, range=[0, 1])), showlegend=False, height=420, margin=dict(l=40, r=40, t=20, b=20))
        st.plotly_chart(fig_rad, use_container_width=True)

    # Peta genetik
    st.subheader("Peta genetik")
    bud = cached_budget(chassis_choice)
    mL, mR = st.columns([1.6, 1])
    with mL:
        st.plotly_chart(linear_map(res.segments), use_container_width=True)
        st.markdown("**Anggaran panjang lingkaran**")
        st.plotly_chart(budget_figure(res.circle_len, MAX_CIRCLE_NT), use_container_width=True)
        st.caption(
            f"Unsur tetap {bud['fixed_nt']} nt; ruang ORF maksimum {bud['max_orf_nt']} nt (≈{bud['max_residues']} residu + stop). "
            f"ORF ini {res.orf_len} nt. Batas {MAX_CIRCLE_NT} nt adalah batas rancangan yang konservatif (Wesselhoeft dkk., 2018; Shen dkk., 2025)."
        )
    with mR:
        st.plotly_chart(circular_map(res.segments), use_container_width=True)

    c_g1, c_g2 = st.columns(2)
    with c_g1:
        st.subheader("Checklist 9 Syarat Mutlak (Tanpa Tipe IIS)")
        st.dataframe(
            pd.DataFrame([{"Syarat Mutlak": k, "Status": "✅ LULUS" if v else "❌ GAGAL"} for k, v in res.hard_gates.items()]),
            use_container_width=True, hide_index=True,
        )
    with c_g2:
        st.subheader("Metrik Mentah Konstruk")
        st.dataframe(
            pd.DataFrame([{"Metrik": k, "Nilai": v} for k, v in res.metrics.items()]),
            use_container_width=True, hide_index=True,
        )

# ================= TAB: KONTROL & VALIDASI =================
with tab_ctrl:
    st.subheader("Kontrol positif dan negatif")
    st.markdown(
        "Setiap kontrol dihitung ulang pada ORF HBc dengan mesin yang sedang aktif. **Kontrol positif** adalah rancangan yang diketahui berfungsi "
        "dan harus **GO**. **Kontrol negatif** membawa satu cacat tunggal dan harus **NO-GO oleh gerbang yang sesuai**. "
        "Rubrik dianggap valid pada tingkat gerbang bila semua kontrol cocok; skor tidak dipakai sebagai ukuran validasi."
    )
    ctr = cached_controls()
    dfc = pd.DataFrame([{
        "Kode": c["code"], "Peran": c["role"], "Diharapkan": c["expected"] + (f" ({c['expected_gate']})" if c["expected_gate"] else ""),
        "Skor": round(c["score"], 3), "Hasil": c["verdict"], "Gerbang gagal": ", ".join(c["failed_gates"]) or "—",
        "Sesuai": "✅" if c["concordant"] else "❌",
    } for c in ctr])
    st.dataframe(dfc, use_container_width=True, hide_index=True)
    n_ok = sum(c["concordant"] for c in ctr)
    (st.success if n_ok == len(ctr) else st.error)(f"{n_ok} dari {len(ctr)} kontrol sesuai harapan.")
    st.markdown("**Kalibrasi gerbang identitas IRES** (ambang lolos 0,70)")
    st.dataframe(pd.read_csv(os.path.join(os.path.dirname(__file__), "data", "ires_calibration.csv")), use_container_width=True, hide_index=True)
    st.caption("Gerbang ini mendeteksi penggantian atau pengacakan IRES, bukan mutasi titik. Kontrol dirancang penulis; hasilnya menunjukkan gerbang bekerja, bukan bahwa skor memprediksi efisiensi sirkularisasi.")

# ================= TAB 2: BATCH MULTI-ANTIGEN =================
with tab_batch:
    st.subheader("Uji Tukar-Pasang (Plug-and-Play) Lintas Banyak Antigen Sekaligus")
    st.write("Pilih beberapa antigen sekaligus untuk menguji konsistensi performa chassis CIRC yang sama terhadap berbagai muatan.")
    selected_batch = st.multiselect(
        "Pilih Antigen untuk Diuji Serentak",
        options=list(lib_by_name.keys()),
        default=list(lib_by_name.keys()),
    )
    if st.button("⚡ Jalankan Evaluasi Batch", type="primary"):
        batch_rows = []
        sub_matrix = []
        for lbl in selected_batch:
            it = lib_by_name[lbl]
            o_dna = it["sequence"] if it["seq_type"] == "DNA" else reverse_translate(it["sequence"])
            r = evaluate_construct(it["id"], o_dna, chassis_name=chassis_choice)
            batch_rows.append({
                "Antigen": it["id"],
                "Kategori": it["category"],
                "ORF (nt)": r.orf_len,
                "Lingkaran (nt)": r.circle_len,
                "Skor v2.1": r.composite_score,
                "Putusan": r.verdict,
                "Syarat Gagal": ", ".join(r.failed_gates) if r.failed_gates else "-",
            })
            row_sub = {"Antigen": it["id"], **r.subscores}
            sub_matrix.append(row_sub)

        df_batch = pd.DataFrame(batch_rows)
        st.dataframe(df_batch, use_container_width=True, hide_index=True)

        fig_b2 = px.bar(
            df_batch, x="Skor v2.1", y="Antigen", color="Putusan", orientation="h", text="Skor v2.1",
            color_discrete_map={"GO": "#009E73", "GO-BERSYARAT": "#E69F00", "NO-GO": "#D55E00"},
            range_x=[0, 1.0],
        )
        fig_b2.add_vline(x=0.70, line_dash="dash", line_color="#009E73")
        fig_b2.update_layout(yaxis={"categoryorder": "total ascending"}, height=420)
        st.plotly_chart(fig_b2, use_container_width=True)

        st.subheader("Heatmap Subskor Lintas Antigen")
        df_hm = pd.DataFrame(sub_matrix).set_index("Antigen")
        fig_hm = px.imshow(df_hm, text_auto=".2f", color_continuous_scale="RdYlGn", zmin=0, zmax=1, aspect="auto")
        st.plotly_chart(fig_hm, use_container_width=True)

        st.download_button(
            "⬇️ Unduh Hasil Batch (.csv)",
            data=df_batch.to_csv(index=False),
            file_name="hasil_batch_plugnplay.csv",
            mime="text/csv",
        )

# ================= TAB 3: GIBSON & VALIDATION PRIMERS =================
with tab_gibson:
    st.subheader(f"Desain Primer Gibson Assembly & Validasi — {res.antigen_name}")
    st.info("Perakitan menggunakan **Gibson Assembly** (bebas situs enzim Tipe IIS). Dua fragmen: IRES–ORF (di-PCR dari plasmid pUC57_IRES_HBc) dan backbone pUC57-CIRC linear (T7, intron, E2, HA5, AC30 … HA3, E1), disambung lewat overhang 22 nt.")

    st.markdown("#### 1. Primer Gibson Assembly (Kloning Seamless)")
    df_gib = pd.DataFrame(res.primers["gibson"])
    st.dataframe(df_gib, use_container_width=True, hide_index=True)

    st.markdown("#### 2. Primer Templat IVT (Run-off PCR)")
    df_ivt = pd.DataFrame(res.primers["ivt"])
    st.dataframe(df_ivt, use_container_width=True, hide_index=True)

    st.markdown("#### 3. Primer Validasi Sirkularitas (RT-PCR BSJ Divergen, Konvergen & Probe RNase H)")
    df_val = pd.DataFrame(res.primers["validation"])
    st.dataframe(df_val, use_container_width=True, hide_index=True)

    all_primers_df = pd.concat([df_gib, df_ivt, df_val], ignore_index=True)
    d1, d2, d3, d4 = st.columns(4)
    d1.download_button("⬇️ Primer (.csv)", all_primers_df.to_csv(index=False), f"primers_{res.antigen_name}.csv", "text/csv")
    d2.download_button("⬇️ GenBank (.gb)", res.genbank_precursor, f"CIRC_{res.antigen_name}_templat_T7.gb", "text/plain")
    d3.download_button("⬇️ FASTA Prekursor", f">CIRC_{res.antigen_name}_precursor\n{res.precursor_dna}\n", f"CIRC_{res.antigen_name}.fasta", "text/plain")
    lock_payload = {
        "antigen_name": res.antigen_name,
        "chassis": res.chassis_name,
        "verdict": res.verdict,
        "composite_score": res.composite_score,
        "sha256_lock": res.sha256_lock,
        "hard_gates": res.hard_gates,
        "subscores": res.subscores,
        "metrics": res.metrics,
    }
    d4.download_button("⬇️ design_lock.json", json.dumps(lock_payload, indent=2), f"design_lock_{res.antigen_name}.json", "application/json")

# ================= TAB 4: PANDUAN LAB =================
with tab_lab:
    st.subheader("Alur Validasi In Silico → In Vitro (Target 2 Bulan)")
    st.markdown("""
1. **Kunci Desain (In Silico):** Pilih antigen (utama: **HBc**, pembanding *plug-and-play*: **sfGFP**) → pastikan putusan **GO** (≥ 0,70) tanpa syarat mutlak gagal → unduh `design_lock.json`, `.gb`, dan daftar primer.
2. **Perakitan Gibson Assembly:** Linearisasi backbone `pUC57-CIRC` dengan `Gibson_Backbone_F/R`, amplifikasi IRES–ORF dengan `Gibson_Insert_F/R` (overhang 22 nt), rakit pada 50 °C selama 30–60 menit → transformasi *E. coli* DH5α → verifikasi Sanger 100%.
3. **Templat IVT & Transkripsi T7:** PCR templat linear dengan `IVT_T7_F` + `IVT_R_E1` (ujung 3' tepat di E1) → transkripsi in vitro T7 → cerna DNA dengan DNase I (37 °C, 20 menit).
4. **Sirkularisasi CIRC (1 Intron *Anabaena*):** Tambah GTP 2 mM dalam bufer CIRC (HEPES 50 mM pH 6,8, MgCl₂ 6 mM), inkubasi 55 °C selama 60 menit (*time course* 0–60 mnt; verifikasi terhadap Metode Shen dkk. 2025).
5. **Pemurnian 3 Lapis:** RNase R (cerna RNA linear) + Quick CIP (buang 5'-trifosfat) → kromatografi selulosa (buang dsRNA) → urea-PAGE *crush & soak* (ambil pita monomer lingkaran).
6. **Validasi Gate 1 (5 Uji Ortogonal):** Urea-PAGE, resistensi RNase R (≥ 80%), RT-PCR divergen BSJ + Sanger (cocok E1|E2), *nicking* RNase H (1 pita monomer), dan *dot blot* J2 (dsRNA).
7. **Uji Translasi (Opsi GFP):** Bandingkan `circRNA-sfGFP` vs `mRNA linear-sfGFP` pada **lisat retikulosit kelinci** (hasil hitungan jam) atau **HEK293T**.
""")
