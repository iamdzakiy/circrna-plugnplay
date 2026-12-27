"""Uji batas panjang antigen: ORF sintetik (komposisi asam amino proteom manusia, benih tetap) dari 300 sampai 3600 nt
dievaluasi pada tulang punggung utama. Keluaran: data/length_sweep.csv"""
import csv, os, random, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from src.circrna_pnp import rubric_v21 as r

AA = "ACDEFGHIKLMNPQRSTVWY"
W = [7.0, 2.3, 4.7, 7.1, 3.7, 6.6, 2.6, 4.4, 5.7, 10.0, 2.1, 3.6, 6.3, 4.7, 5.6, 8.3, 5.4, 6.0, 1.2, 2.7]  # % proteom manusia (UniProt, dibulatkan)

def make_orf(n_nt, seed=20260101):
    rng = random.Random(seed)
    n_aa = n_nt // 3 - 1
    prot = "M" + "".join(rng.choices(AA, W, k=n_aa - 1))
    return r.reverse_translate(prot)

rows = []
for n in [300, 600, 900, 1200, 1500, 1800, 2100, 2400, 2700, 2721, 2724, 3000, 3600]:
    orf = make_orf(n)
    t = time.time()
    e = r.evaluate_construct(f"sim{n}", orf)
    rows.append({"orf_nt": len(orf), "residues": len(orf) // 3 - 1, "circle_nt": e.circle_len, "precursor_nt": e.precursor_len,
                 "score": e.composite_score, "verdict": e.verdict, "failed_gates": ";".join(e.failed_gates),
                 "dsrna_max_bp": e.metrics["dsrna_max_bp"], "mfe_per_nt": e.metrics["mfe_per_nt"], "seconds": round(time.time() - t, 1)})
    print(rows[-1], flush=True)
os.makedirs(os.path.join(os.path.dirname(__file__), "..", "data"), exist_ok=True)
with open(os.path.join(os.path.dirname(__file__), "..", "data", "length_sweep.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
