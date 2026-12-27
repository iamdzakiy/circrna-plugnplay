from __future__ import annotations
import datetime
import re
from typing import Dict, List, Tuple


def clean_dna(seq: str) -> str:
    return re.sub(r"[^ACGTUacgtu]", "", seq).upper().replace("U", "T")


def revcomp(seq: str) -> str:
    return clean_dna(seq).translate(str.maketrans("ACGT", "TGCA"))[::-1]


def gc_pct(seq: str) -> float:
    s = clean_dna(seq)
    return round(100.0 * (s.count("G") + s.count("C")) / max(1, len(s)), 1)


def estimate_tm_basic(seq: str) -> float:
    """Estimasi Tm cepat (aturan Wallace/Marmur-Doty) untuk panduan awal sebelum Primer3."""
    s = clean_dna(seq)
    n = len(s)
    if n == 0:
        return 0.0
    gc = s.count("G") + s.count("C")
    at = n - gc
    if n < 14:
        return round(2.0 * at + 4.0 * gc, 1)
    return round(64.9 + 41.0 * (gc - 16.4) / n, 1)


try:  # primer3-py: model termodinamika nearest-neighbor (SantaLucia 1998)
    import primer3 as _p3
    _P3 = dict(mv_conc=50.0, dv_conc=1.5, dntp_conc=0.2, dna_conc=250.0)
except Exception:  # pragma: no cover
    _p3 = None


def tm_thermo(seq: str) -> float:
    """Tm dari primer3-py bila terpasang; bila tidak, kembali ke aturan Wallace/Marmur-Doty."""
    s = clean_dna(seq)
    if _p3 is None or len(s) < 8:
        return estimate_tm_basic(s)
    return round(_p3.calc_tm(s, **_P3), 1)


def hairpin_dg(seq: str) -> float | None:
    s = clean_dna(seq)
    return None if _p3 is None or len(s) < 8 else round(_p3.calc_hairpin(s, **_P3).dg / 1000.0, 1)


def homodimer_dg(seq: str) -> float | None:
    s = clean_dna(seq)
    return None if _p3 is None or len(s) < 8 else round(_p3.calc_homodimer(s, **_P3).dg / 1000.0, 1)


def _pick_binding_region(seq: str, target_tm: float = 60.0, min_len: int = 18, max_len: int = 26) -> str:
    s = clean_dna(seq)
    best = s[:min_len]
    best_diff = abs(tm_thermo(best) - target_tm)
    for k in range(min_len, min(max_len, len(s)) + 1):
        cand = s[:k]
        diff = abs(tm_thermo(cand) - target_tm)
        if diff < best_diff:
            best = cand
            best_diff = diff
    return best


def design_gibson_and_validation_primers(
    orf_dna: str,
    ires_seq: str,
    ha5_seq: str,
    ha3_seq: str,
    spacer5_seq: str,
    ac30_seq: str,
    intron_seq: str,
    e1_seq: str,
    t7_seq: str = "TAATACGACTCACTATA",
    overlap_nt: int = 22,
) -> Dict[str, List[Dict[str, str | float | int]]]:
    """Merancang primer Gibson Assembly (bebas Tipe IIS), templat IVT, dan validasi BSJ/Konvergen."""
    orf = clean_dna(orf_dna)
    ires = clean_dna(ires_seq)
    ha3 = clean_dna(ha3_seq)
    spacer5 = clean_dna(spacer5_seq)
    ac30 = clean_dna(ac30_seq)
    intron = clean_dna(intron_seq)
    e1 = clean_dna(e1_seq)

    # 1. Gibson (2 fragmen). Gen sisipan = IRES + ORF antigen, diamplifikasi dari plasmid templat pUC57_IRES_HBc.
    #    Backbone (T7, intron, E2, HA5, AC30 ... HA3, E1) dipesan terpisah dan dilinearisasi pada celah IRES-ORF.
    ha5 = clean_dna(ha5_seq)
    left_ctx = ha5 + ac30                 # hulu IRES pada prekursor
    right_ctx = ha3 + e1                  # hilir ORF pada prekursor
    ov_left = left_ctx[-overlap_nt:]
    ov_right = right_ctx[:overlap_nt]

    cas_f_bind = _pick_binding_region(ires, target_tm=60.0)
    cas_r_bind = _pick_binding_region(revcomp(orf), target_tm=60.0)

    ins_f = ov_left.lower() + cas_f_bind
    ins_r = revcomp(ov_right).lower() + cas_r_bind

    bb_f = _pick_binding_region(right_ctx, target_tm=60.0)
    bb_r = _pick_binding_region(revcomp(left_ctx), target_tm=60.0, max_len=40)

    gibson_list = [
        {
            "Nama": "Gibson_Insert_F",
            "Peran": "Amplifikasi IRES + ORF dari pUC57_IRES_HBc; overhang 22 nt ke ujung 3' AC30",
            "Urutan (5'->3')": ins_f,
            "Panjang (nt)": len(ins_f),
            "Tm Bind (°C)": estimate_tm_basic(cas_f_bind),
            "GC (%)": gc_pct(ins_f),
        },
        {
            "Nama": "Gibson_Insert_R",
            "Peran": "Amplifikasi IRES + ORF dari pUC57_IRES_HBc; overhang 22 nt ke ujung 5' HA3",
            "Urutan (5'->3')": ins_r,
            "Panjang (nt)": len(ins_r),
            "Tm Bind (°C)": estimate_tm_basic(cas_r_bind),
            "GC (%)": gc_pct(ins_r),
        },
        {
            "Nama": "Gibson_Backbone_F",
            "Peran": "Linearisasi backbone pUC57-CIRC (mulai 5' HA3)",
            "Urutan (5'->3')": bb_f,
            "Panjang (nt)": len(bb_f),
            "Tm Bind (°C)": estimate_tm_basic(bb_f),
            "GC (%)": gc_pct(bb_f),
        },
        {
            "Nama": "Gibson_Backbone_R",
            "Peran": "Linearisasi backbone pUC57-CIRC (mundur dari 3' AC30)",
            "Urutan (5'->3')": bb_r,
            "Panjang (nt)": len(bb_r),
            "Tm Bind (°C)": estimate_tm_basic(bb_r),
            "GC (%)": gc_pct(bb_r),
        },
    ]

    # 2. IVT Template Run-off PCR Primers
    t7_f = t7_seq + intron[:15]
    r_e1_raw = revcomp((ha3 + e1)[-24:])
    ivt_list = [
        {
            "Nama": "IVT_T7_F",
            "Peran": "PCR templat linear IVT (promotor T7 + awal intron Ana)",
            "Urutan (5'->3')": t7_f,
            "Panjang (nt)": len(t7_f),
            "Tm Bind (°C)": estimate_tm_basic(t7_f),
            "GC (%)": gc_pct(t7_f),
        },
        {
            "Nama": "IVT_R_E1",
            "Peran": "Reverse ujung 3' tepat di E1 (run-off transkripsi)",
            "Urutan (5'->3')": r_e1_raw,
            "Panjang (nt)": len(r_e1_raw),
            "Tm Bind (°C)": estimate_tm_basic(r_e1_raw),
            "GC (%)": gc_pct(r_e1_raw),
        },
    ]

    # 3. Validation Primers (BSJ Divergen + Konvergen + Probe RNase H)
    # BSJ-F di ujung 3' ORF (60 nt sebelum stop); BSJ-R di wilayah AC30/IRES-hulu agar TIDAK jatuh di lengan HA5!
    bsj_f_region = orf[-80:-40] if len(orf) >= 85 else orf[:25]
    bsj_f = _pick_binding_region(bsj_f_region, target_tm=60.0)
    bsj_r_target = ires[:45]  # aman dari lengan homologi HA5/HA3
    bsj_r = _pick_binding_region(revcomp(bsj_r_target), target_tm=60.0)

    konv_f = _pick_binding_region(ires[-140:-100], target_tm=60.0)
    konv_r_region = orf[40:90] if len(orf) >= 95 else orf[:25]
    konv_r = _pick_binding_region(revcomp(konv_r_region), target_tm=60.0)

    rnaseh_probe = revcomp(orf[100:120]) if len(orf) >= 125 else revcomp(ires[100:120])

    val_list = [
        {
            "Nama": "BSJ_Divergen_F",
            "Peran": "Hanya produk lingkaran (ujung 3' ORF menuju E1|E2)",
            "Urutan (5'->3')": bsj_f,
            "Panjang (nt)": len(bsj_f),
            "Tm Bind (°C)": estimate_tm_basic(bsj_f),
            "GC (%)": gc_pct(bsj_f),
        },
        {
            "Nama": "BSJ_Divergen_R",
            "Peran": "Hanya produk lingkaran (di 5' IRES, aman dari lengan homologi)",
            "Urutan (5'->3')": bsj_r,
            "Panjang (nt)": len(bsj_r),
            "Tm Bind (°C)": estimate_tm_basic(bsj_r),
            "GC (%)": gc_pct(bsj_r),
        },
        {
            "Nama": "Konvergen_F",
            "Peran": "Kontrol total RNA (lingkaran + prekursor, di 3' IRES)",
            "Urutan (5'->3')": konv_f,
            "Panjang (nt)": len(konv_f),
            "Tm Bind (°C)": estimate_tm_basic(konv_f),
            "GC (%)": gc_pct(konv_f),
        },
        {
            "Nama": "Konvergen_R",
            "Peran": "Kontrol total RNA (di awal ORF antigen)",
            "Urutan (5'->3')": konv_r,
            "Panjang (nt)": len(konv_r),
            "Tm Bind (°C)": estimate_tm_basic(konv_r),
            "GC (%)": gc_pct(konv_r),
        },
        {
            "Nama": "Probe_RNaseH_ssDNA",
            "Peran": "Uji nicking topologi (1 pita = monomer lingkaran)",
            "Urutan (5'->3')": rnaseh_probe,
            "Panjang (nt)": len(rnaseh_probe),
            "Tm Bind (°C)": estimate_tm_basic(rnaseh_probe),
            "GC (%)": gc_pct(rnaseh_probe),
        },
    ]

    for row in gibson_list + ivt_list + val_list:
        full = row["Urutan (5'->3')"]
        bind = "".join(c for c in full if c.isupper()) or full  # bagian pengikat (tanpa ekor overhang huruf kecil)
        row["Tm Bind (°C)"] = tm_thermo(bind)
        row["Hairpin dG (kcal/mol)"] = hairpin_dg(bind)
        row["Homodimer dG (kcal/mol)"] = homodimer_dg(bind)
    return {"gibson": gibson_list, "ivt": ivt_list, "validation": val_list}


def export_genbank(
    locus_name: str,
    sequence: str,
    features: List[Tuple[str, int, int, str]],
    circular: bool = False,
) -> str:
    """Menghasilkan teks berkas GenBank (.gb) yang siap dibuka di SnapGene / Benchling."""
    seq = clean_dna(sequence).lower()
    topo = "circular" if circular else "linear"
    today = datetime.date.today().strftime("%d-%b-%Y").upper()
    safe_locus = re.sub(r"[^A-Za-z0-9_]", "_", locus_name)[:16]

    lines = [
        f"LOCUS       {safe_locus:<16} {len(seq):>5} bp    DNA     {topo:<8} SYN {today}",
        f"DEFINITION  circRNA Plug-and-Play Construct ({locus_name}) - CIRC 1-Intron.",
        "FEATURES             Location/Qualifiers",
    ]
    for name, start_1, end_1, ftype in features:
        if end_1 >= start_1:
            lines.append(f"     {ftype:<15} {start_1}..{end_1}")
            lines.append(f'                     /label="{name}"')
    lines.append("ORIGIN")
    for i in range(0, len(seq), 60):
        chunk = seq[i : i + 60]
        parts = [chunk[j : j + 10] for j in range(0, len(chunk), 10)]
        lines.append(f"{i+1:>9} " + " ".join(parts))
    lines.append("//")
    return "\n".join(lines) + "\n"
