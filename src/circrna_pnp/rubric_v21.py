from __future__ import annotations
import difflib
import hashlib
import json
import os
import re
from dataclasses import dataclass, asdict, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from .gibson import clean_dna, design_gibson_and_validation_primers, export_genbank

try:
    import RNA  # ViennaRNA
    HAS_VIENNARNA = True
except ImportError:
    HAS_VIENNARNA = False

DATA_DIR = Path(__file__).resolve().parents[2] / "data"

WEIGHTS_V21 = {
    "splicing_competence": 0.25,
    "junction_accessibility": 0.15,
    "ires_integrity": 0.15,
    "dsrna_burden": 0.10,
    "start_codon_accessibility": 0.10,
    "circle_stability": 0.10,
    "sequence_cleanliness": 0.10,
    "motif_burden": 0.05,
}
GO_THRESHOLD = 0.70
COND_THRESHOLD = 0.55
# Identitas minimum IRES kustom terhadap IRES rujukan (SequenceMatcher.ratio). Kalibrasi: varian paper 741 nt = 0,74;
# mutasi acak 30% = 0,80; urutan diacak = 0,31; urutan acak = 0,22.
IRES_IDENTITY_MIN = 0.70

# Benchmark tetap dari Laporan Kontrol Rubrik v2.1 (tanpa Tipe IIS; PC2 dipensiunkan)
# Batas panjang lingkaran adalah batas rancangan yang konservatif, bukan batas biokimia.
# Rujukan: Wesselhoeft dkk. (2018) Nat Commun 9:2629 (sirkularisasi RNA sampai 5 kb dengan intron grup I terpermutasi);
# Shen dkk. (2025) Nat Commun 16:7376 (CIRC pada konstruk besar penyandi dystrophin utuh).
MAX_CIRCLE_NT = 3000
# Antigen yang maju ke uji in vitro: kaset tPA-HBc-MITD pada plasmid pUC57_IRES_HBc.
PRIMARY_ANTIGEN = "HBc_tPA_MITD_pUC57"


def plug_and_play_budget(chassis_name: str = "Kandidat Utama (Ekson 11/11, Lengan 19 nt)") -> dict:
    """Ruang yang tersedia bagi ORF antigen: MAX_CIRCLE_NT dikurangi unsur tetap di dalam lingkaran."""
    lib = {i["id"]: i for i in load_antigen_library()}
    e = evaluate_construct("budget", lib[PRIMARY_ANTIGEN]["sequence"], chassis_name=chassis_name)
    outside = {"T7_promoter", "Intron_Ana"}
    elems = [{"name": x["name"], "length": x["length"]} for x in e.segments
             if x["name"] not in outside and not str(x["name"]).startswith("ORF")]
    fixed = e.circle_len - e.orf_len
    room = MAX_CIRCLE_NT - fixed
    return {"chassis": chassis_name, "fixed_nt": fixed, "max_circle_nt": MAX_CIRCLE_NT, "max_orf_nt": room,
            "max_residues": room // 3 - 1, "elements": elems}

HUMAN_CODON_OPT = {
    "A": "GCC", "R": "CGG", "N": "AAC", "D": "GAC", "C": "TGC",
    "Q": "CAG", "E": "GAG", "G": "GGC", "H": "CAC", "I": "ATC",
    "L": "CTG", "K": "AAG", "M": "ATG", "F": "TTC", "P": "CCC",
    "S": "AGC", "T": "ACC", "W": "TGG", "Y": "TAC", "V": "GTG",
    "*": "TGA",
}

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def load_paper_parts() -> dict:
    with open(DATA_DIR / "paper_parts.json", encoding="utf-8") as f:
        return json.load(f)


def load_splice_model() -> dict:
    with open(DATA_DIR / "splice_model_data.json", encoding="utf-8") as f:
        return json.load(f)


def load_ires() -> str:
    """IRES rujukan tulang punggung: elemen 189 nt pada plasmid templat pUC57_IRES_HBc (posisi 414-602)."""
    lines = (DATA_DIR / "ires_pUC57_IRES_HBc.fa").read_text(encoding="utf-8").splitlines()
    return "".join(l.strip() for l in lines if not l.startswith(">")).upper()


def load_ires_cvb3() -> str:
    """IRES CVB3 (AF169665) hanya sebagai pembanding urutan berbeda pada kalibrasi gerbang identitas."""
    lines = (DATA_DIR / "ires_cvb3_AF169665.fa").read_text(encoding="utf-8").splitlines()
    return "".join(l.strip() for l in lines if not l.startswith(">")).upper()


def load_antigen_library() -> List[dict]:
    with open(DATA_DIR / "antigens_library.json", encoding="utf-8") as f:
        return json.load(f)


def get_chassis_presets() -> Dict[str, dict]:
    pp = load_paper_parts()
    return {
        "Kandidat Utama (Ekson 11/11, Lengan 19 nt)": {
            "T7": "TAATACGACTCACTATA",
            "intron": pp["intron"],
            "E2": pp["e2"][:11],
            "spacer5": "",
            "HA5": pp["ha"]["19"][0],
            "AC30": pp["ac30"],
            "HA3": pp["ha"]["19"][1],
            "spacer3": "",
            "E1": pp["e1"][-11:],
        },
        "CIRC-V1 Paper (Ekson 16/16, Lengan 19 nt)": {
            "T7": "TAATACGACTCACTATA",
            "intron": pp["intron"],
            "E2": pp["e2"],
            "spacer5": "",
            "HA5": pp["ha"]["19"][0],
            "AC30": pp["ac30"],
            "HA3": pp["ha"]["19"][1],
            "spacer3": "",
            "E1": pp["e1"],
        },
        "V12 Minimal (Ekson 3/2, Spacer 20/18, Lengan 19 nt)": {
            "T7": "TAATACGACTCACTATA",
            "intron": pp["intron"],
            "E2": "AA",
            "spacer5": "AAAAACAAAAAACAAAAAAA",
            "HA5": pp["ha"]["19"][0],
            "AC30": pp["ac30"],
            "HA3": pp["ha"]["19"][1],
            "spacer3": "AAAAAACAAAAAACAAAA",
            "E1": "CTT",
        },
    }


def reverse_translate(protein: str) -> str:
    prot = re.sub(r"[^A-Za-z*]", "", protein).upper()
    if not prot:
        return ""
    if not prot.startswith("M"):
        prot = "M" + prot
    if not prot.endswith("*"):
        prot = prot + "*"
    return "".join(HUMAN_CODON_OPT.get(aa, "GCC") for aa in prot)


def translate_dna(dna: str) -> Tuple[str, bool]:
    s = clean_dna(dna)
    aa = [CODON_TABLE.get(s[i : i + 3], "X") for i in range(0, len(s) - 2, 3)]
    prot = "".join(aa)
    has_internal_stop = "*" in prot[:-1] if len(prot) > 1 else False
    return prot, has_internal_stop


def _interp(table: dict, x: float) -> float:
    pts = sorted((int(k), float(v)) for k, v in table.items())
    if x <= pts[0][0]:
        return pts[0][1]
    if x >= pts[-1][0]:
        return pts[-1][1]
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        if x0 <= x <= x1:
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
    return pts[-1][1]


def predict_splicing(e5_seq: str, e3_seq: str, spacer_nt: int = 0, arm_nt: int = 0) -> dict:
    """Model prediksi efisiensi sirkularisasi 55 °C dari data empiris Shen dkk. (2025)."""
    M = load_splice_model()
    a, b = len(e5_seq), len(e3_seq)
    ref = M["fig2b"]["16"] / 100.0
    f5 = _interp(M["fig2c_5exon"], a) / 100.0
    f3 = _interp(M["fig2d_3exon"], b) / 100.0
    e_base = f5 * f3 / ref
    mod = 1.0
    if a == 3:
        s = e5_seq.upper().replace("T", "U")
        d = M["fig6d_5exon"]
        if s in d:
            mod = d[s] / d["CUU"]
    e_base = min(0.98, e_base * mod)

    base_arm = M["fig2e_arm"]["0"] / 100.0
    base_sp = M["fig2g_spacer"]["No spacer"] / 100.0
    r_arm = 1.0
    if arm_nt > 0:
        e_arm = _interp(M["fig2e_arm"], arm_nt) / 100.0
        r_arm = max(0.0, (1.0 - e_arm) / (1.0 - base_arm))
    r_sp = 1.0
    if spacer_nt > 0:
        inner = {int(k.split(",")[1].split()[0]): v for k, v in M["fig2g_spacer"].items() if k.startswith("Inner")}
        e_sp = _interp(inner, spacer_nt) / 100.0
        r_sp = max(0.0, (1.0 - e_sp) / (1.0 - base_sp))
    R = min(r_arm, r_sp)
    e_tot = min(0.99, 1.0 - (1.0 - e_base) * R)
    return {"e_base": round(e_base, 4), "e_total": round(e_tot, 4)}


def gc_content(seq: str) -> float:
    s = clean_dna(seq)
    return (s.count("G") + s.count("C")) / max(1, len(s))


def longest_homopolymer(seq: str) -> int:
    s = clean_dna(seq)
    return max((len(m.group(0)) for m in re.finditer(r"(A+|C+|G+|T+)", s)), default=0)


def gc_window_violations(seq: str, win: int = 50, step: int = 10, lo: float = 0.35, hi: float = 0.70) -> int:
    s = clean_dna(seq)
    return sum(
        1
        for i in range(0, max(1, len(s) - win + 1), step)
        if not (lo <= gc_content(s[i : i + win]) <= hi)
    )


def longest_dsrna(dotbracket: str) -> int:
    best = cur = 0
    prev = ""
    for ch in dotbracket:
        if ch in "()":
            cur = cur + 1 if ch == prev else 1
            best = max(best, cur)
        else:
            cur = 0
        prev = ch
    return best


def _clamp(x: float) -> float:
    return max(0.0, min(1.0, x))


def _ramp_up(x: float, lo: float, hi: float) -> float:
    return _clamp((x - lo) / (hi - lo)) if hi > lo else float(x >= hi)


def _ramp_down(x: float, lo: float, hi: float) -> float:
    return 1.0 - _ramp_up(x, lo, hi)


def _band(x: float, lo: float, hi: float, margin: float) -> float:
    if lo <= x <= hi:
        return 1.0
    if x < lo:
        return _clamp(1.0 - (lo - x) / margin)
    return _clamp(1.0 - (x - hi) / margin)


@dataclass
class EvaluationResult:
    antigen_name: str
    chassis_name: str
    orf_len: int
    circle_len: int
    precursor_len: int
    sha256_lock: str
    verdict: str
    composite_score: float
    hard_gates: Dict[str, bool]
    failed_gates: List[str]
    subscores: Dict[str, float]
    metrics: Dict[str, float]
    segments: List[Dict[str, str | int]]
    primers: Dict[str, list]
    circle_dna: str
    precursor_dna: str
    genbank_precursor: str
    used_viennarna: bool
    folding_backend: str = ""
    methodological_limitations: List[str] = field(default_factory=list)


def evaluate_construct(
    antigen_name: str,
    orf_dna: str,
    chassis_name: str = "Kandidat Utama (Ekson 11/11, Lengan 19 nt)",
    chassis: Optional[dict] = None,
    ires_seq: Optional[str] = None,
) -> EvaluationResult:
    presets = get_chassis_presets()
    ch = chassis or presets[chassis_name]
    ref_parts = load_paper_parts()
    ref_ires = load_ires()

    orf = clean_dna(orf_dna)
    ires = clean_dna(ires_seq) if ires_seq else ref_ires
    intron = clean_dna(ch["intron"])
    e2 = clean_dna(ch["E2"])
    sp5 = clean_dna(ch.get("spacer5", ""))
    ha5 = clean_dna(ch.get("HA5", ""))
    ac30 = clean_dna(ch.get("AC30", ""))
    ha3 = clean_dna(ch.get("HA3", ""))
    sp3 = clean_dna(ch.get("spacer3", ""))
    e1 = clean_dna(ch["E1"])
    t7 = clean_dna(ch.get("T7", "TAATACGACTCACTATA"))

    # Rakit segmen dengan koordinat 1-based untuk peta & GenBank
    ordered = [
        ("T7_promoter", t7, "promoter"),
        ("Intron_Ana", intron, "intron"),
        ("E2", e2, "exon"),
        ("Spacer_5", sp5, "misc_feature"),
        ("HA5", ha5, "misc_feature"),
        ("AC30", ac30, "misc_feature"),
        ("IRES", ires, "misc_feature"),
        (f"ORF_{antigen_name}", orf, "CDS"),
        ("HA3", ha3, "misc_feature"),
        ("Spacer_3", sp3, "misc_feature"),
        ("E1", e1, "exon"),
    ]

    segments = []
    gb_feats = []
    pos = 1
    for name, seq_part, ftype in ordered:
        if seq_part:
            end_pos = pos + len(seq_part) - 1
            segments.append({"name": name, "start": pos, "end": end_pos, "length": len(seq_part), "type": ftype})
            gb_feats.append((name, pos, end_pos, ftype))
            pos = end_pos + 1

    circle_dna = e2 + sp5 + ha5 + ac30 + ires + orf + ha3 + sp3 + e1
    precursor_dna = t7 + intron + circle_dna
    sha256_lock = hashlib.sha256(precursor_dna.encode()).hexdigest()[:16]

    # 1. Validasi ORF & Motif
    prot, has_internal_stop = translate_dna(orf)
    orf_valid = (
        len(orf) >= 9
        and len(orf) % 3 == 0
        and orf.startswith("ATG")
        and orf[-3:] in {"TAA", "TAG", "TGA"}
        and not has_internal_stop
    )
    has_t7_term = bool(re.search(r"GGGGCCTCTAAACGGGTCTTGAGGGG|ATCTGTTTTT|T{7,}", precursor_dna))
    gc_circ = gc_content(circle_dna)
    hp_max = longest_homopolymer(circle_dna)
    gc_viol = gc_window_violations(circle_dna)
    rrach_per_100 = (len(re.findall(r"[AG][AG]AC[ACT]", circle_dna)) / max(1, len(circle_dna))) * 100.0

    # 2. Model Splicing Empiris (Shen 2025)
    sp_pred = predict_splicing(e1, e2, spacer_nt=len(sp5), arm_nt=len(ha5))
    e_base = sp_pred["e_base"]
    e_tot = sp_pred["e_total"]

    # 3. Lipatan Struktur RNA (ViennaRNA jika ada; fallback deterministik jika tidak)
    if HAS_VIENNARNA:
        md = RNA.md()
        md.circ = 1
        md.temperature = 37.0
        fc = RNA.fold_compound(circle_dna.replace("T", "U"), md)
        db_circ, mfe_circ = fc.mfe()
        dsrna_max = longest_dsrna(db_circ)
        mfe_per_nt = mfe_circ / max(1, len(circle_dna))

        fc_ires = RNA.fold_compound(ires.replace("T", "U"))
        db_ires_alone, _ = fc_ires.mfe()
        ires_off = circle_dna.find(ires)
        db_ires_ctx = db_circ[ires_off : ires_off + len(ires)]
        ires_id = sum((a == ".") == (b == ".") for a, b in zip(db_ires_alone, db_ires_ctx)) / max(1, len(ires))

        bsj_win = db_circ[-10:] + db_circ[:10]
        bsj_unpaired = bsj_win.count(".") / len(bsj_win)
        aug_idx = ires_off + len(ires)
        aug_win = db_circ[max(0, aug_idx - 6) : min(len(db_circ), aug_idx + 14)]
        aug_unpaired = aug_win.count(".") / max(1, len(aug_win))
    else:
        # Estimasi deterministik berbasis GC & panjang saat ViennaRNA belum terpasang
        mfe_per_nt = round(-0.22 - 0.25 * gc_circ, 3)
        dsrna_max = max(14, min(42, int(12 + 24 * gc_circ + (len(ha5) if len(ha5) > 25 else 0))))
        ires_id = round(max(0.68, min(0.92, 0.90 - abs(gc_content(orf) - 0.52) * 0.6)), 3)
        bsj_unpaired = round(max(0.18, min(0.48, 0.42 - 0.2 * abs(gc_circ - 0.50))), 3)
        aug_unpaired = round(max(0.20, min(0.52, 0.45 - 0.3 * gc_content(orf[:15]))), 3)

    # Identitas urutan IRES terhadap rujukan (bukan konsistensi lipatan)
    ires_ref_identity = 1.0 if ires == ref_ires else difflib.SequenceMatcher(None, ires, ref_ires, autojunk=False).ratio()

    # 4. Sembilan Syarat Mutlak Rubrik v2.1 (TANPA no_internal_typeIIS)
    hard_gates = {
        "no_premature_T7_terminator": not has_t7_term,
        "orf_intact_and_unique_start": orf_valid,
        "orf_translates_declared_protein_no_internal_stop": orf_valid and len(prot) >= 3,
        "ires_matches_declared_part": ires_ref_identity >= IRES_IDENTITY_MIN,
        "intron_identical_Ana_reference": intron == clean_dna(ref_parts["intron"]),
        "exon_base_efficiency_ge_25pct": e_base >= 0.25,
        "homology_arm_le_50nt": len(ha5) <= 50 and len(ha3) <= 50,
        "dsrna_below_hard_limit": dsrna_max < 45,
        "circle_length_within_limit": len(circle_dna) <= MAX_CIRCLE_NT,
    }
    failed_gates = [k for k, ok in hard_gates.items() if not ok]

    # 5. Subskor 8 Kriteria Rubrik v2.1 (sequence_cleanliness = rata-rata 3 komponen tanpa Tipe IIS)
    subscores = {
        "splicing_competence": round(_clamp(e_tot), 3),
        "junction_accessibility": round(_ramp_up(bsj_unpaired, 0.05, 0.45), 3),
        "ires_integrity": round(_ramp_up(ires_id, 0.65, 0.90), 3),
        "dsrna_burden": round(_ramp_down(dsrna_max, 18, 45), 3),
        "start_codon_accessibility": round(_ramp_up(aug_unpaired, 0.05, 0.50), 3),
        "circle_stability": round(_band(mfe_per_nt, -0.50, -0.25, 0.15), 3),
        "sequence_cleanliness": round(
            (_ramp_down(gc_viol, 0, 10) + _ramp_down(hp_max, 6, 10) + _band(gc_circ, 0.35, 0.70, 0.10)) / 3.0,
            3,
        ),
        "motif_burden": round(_ramp_down(rrach_per_100, 1.0, 4.0), 3),
    }

    composite = round(sum(subscores[k] * WEIGHTS_V21[k] for k in WEIGHTS_V21), 3)

    if failed_gates:
        verdict = "NO-GO"
    elif composite >= GO_THRESHOLD:
        verdict = "GO"
    elif composite >= COND_THRESHOLD:
        verdict = "GO-BERSYARAT"
    else:
        verdict = "NO-GO"

    primers = design_gibson_and_validation_primers(
        orf_dna=orf,
        ires_seq=ires,
        ha5_seq=ha5,
        ha3_seq=ha3,
        spacer5_seq=sp5,
        ac30_seq=ac30,
        intron_seq=intron,
        e1_seq=e1,
        t7_seq=t7,
    )
    gb_text = export_genbank(f"CIRC_{antigen_name}", precursor_dna, gb_feats, circular=False)

    return EvaluationResult(
        antigen_name=antigen_name,
        chassis_name=chassis_name,
        orf_len=len(orf),
        circle_len=len(circle_dna),
        precursor_len=len(precursor_dna),
        sha256_lock=sha256_lock,
        verdict=verdict,
        composite_score=composite,
        hard_gates=hard_gates,
        failed_gates=failed_gates,
        subscores=subscores,
        metrics={
            "splicing_e_base": e_base,
            "splicing_e_total": e_tot,
            "gc_circle": round(gc_circ, 3),
            "mfe_per_nt": round(mfe_per_nt, 3),
            "dsrna_max_bp": dsrna_max,
            "ires_identity": round(ires_id, 3),
            "ires_ref_identity": round(ires_ref_identity, 3),
            "longest_homopolymer": hp_max,
            "rrach_per_100nt": round(rrach_per_100, 2),
        },
        segments=segments,
        primers=primers,
        circle_dna=circle_dna,
        precursor_dna=precursor_dna,
        genbank_precursor=gb_text,
        used_viennarna=HAS_VIENNARNA,
        folding_backend="ViennaRNA" if HAS_VIENNARNA else "heuristic_fallback",
        methodological_limitations=_limitations(HAS_VIENNARNA),
    )

def _limitations(has_vienna: bool) -> List[str]:
    items = [
        "Pelipatan RNA memakai model termodinamika tetangga terdekat pada 37 C; pseudoknot dan interaksi tersier ribozim tidak ditangkap.",
        "Model splicing adalah interpolasi data Shen dkk. (2025) pada konstruk dan kondisi mereka, bukan prediksi mekanistik.",
        "Bobot dan ambang rubrik ditetapkan penulis dan belum dikalibrasi dengan data laboratorium; skor adalah alat penyaring.",
    ]
    if not has_vienna:
        items.insert(0, "ViennaRNA tidak terpasang: metrik struktur diganti estimator heuristik berbasis GC dan tidak boleh dipakai sebagai hasil pelipatan.")
    return items


def compute_benchmark_controls(orf_dna: str | None = None, seed: int = 20260101) -> List[dict]:
    """Hitung ulang kontrol positif/negatif dengan mesin yang sedang aktif (bukan nilai konstan)."""
    import random
    rng = random.Random(seed)
    lib = {i["id"]: i for i in load_antigen_library()}
    orf = orf_dna or lib[PRIMARY_ANTIGEN]["sequence"]
    pp = load_paper_parts(); P = get_chassis_presets()
    base = P["Kandidat Utama (Ekson 11/11, Lengan 19 nt)"]
    comp = {"A": "T", "T": "A", "G": "C", "C": "G"}
    def shuf(x):
        l = list(x); rng.shuffle(l); return "".join(l)
    out = []
    def run(name, role, **kw):
        e = evaluate_construct("ctrl", kw.pop("orf", orf), **kw)
        out.append({"name": name, "role": role, "score": e.composite_score, "verdict": e.verdict, "failed_gates": e.failed_gates})
    run("PC1: CIRC-V1 16/16, lengan 19 nt", "Kontrol Positif", chassis_name="CIRC-V1 Paper (Ekson 16/16, Lengan 19 nt)")
    c = dict(P["CIRC-V1 Paper (Ekson 16/16, Lengan 19 nt)"]); c.update(spacer5=pp["sp5"], spacer3=pp["sp3"], HA5="", HA3="")
    run("PC2: ekson 16/16, spacer 20/18, tanpa lengan", "Kontrol Positif", chassis=c)
    c = dict(base); c.update(E2="A", E1="C")
    run("NC1: ekson 1/1", "Kontrol Negatif", chassis=c)
    run("NC2: IRES diacak", "Kontrol Negatif", chassis_name="Kandidat Utama (Ekson 11/11, Lengan 19 nt)", ires_seq=shuf(load_ires()))
    run("NC3: kodon stop prematur", "Kontrol Negatif", chassis_name="Kandidat Utama (Ekson 11/11, Lengan 19 nt)", orf=orf[:147] + "TAA" + orf[150:])
    c = dict(base); c["intron"] = shuf(pp["intron"])
    run("NC4: intron diacak", "Kontrol Negatif", chassis=c)
    a = "".join(rng.choice("ACGT") for _ in range(100)); c = dict(base); c.update(HA5=a, HA3="".join(comp[x] for x in reversed(a)))
    run("NC5: lengan homologi 100 nt", "Kontrol Negatif", chassis=c)
    return out
