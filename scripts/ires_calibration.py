"""Kalibrasi gerbang identitas IRES (ires_matches_declared_part): urutan uji terhadap IRES rujukan pada pUC57_IRES_HBc.
Keluaran: data/ires_calibration.csv"""
import csv, os, random, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from src.circrna_pnp import rubric_v21 as r

ref = r.load_ires(); rng = random.Random(20260101)
orf = {a["id"]: a for a in r.load_antigen_library()}[r.PRIMARY_ANTIGEN]["sequence"]
def mutate(s, frac):
    s = list(s)
    for i in rng.sample(range(len(s)), round(frac * len(s))):
        s[i] = rng.choice([c for c in "ACGT" if c != s[i]])
    return "".join(s)
def shuf(s):
    l = list(s); rng.shuffle(l); return "".join(l)
tests = [("IRES rujukan (tanpa perubahan)", ref), ("5% mutasi titik acak", mutate(ref, .05)), ("10% mutasi titik acak", mutate(ref, .10)),
         ("30% mutasi titik acak", mutate(ref, .30)), ("IRES teracak (komposisi sama)", shuf(ref)),
         ("Urutan acak 189 nt", "".join(rng.choice("ACGT") for _ in range(len(ref)))),
         ("IRES CVB3 AF169665.1 (660 nt)", r.load_ires_cvb3())]
rows = []
for name, s in tests:
    e = r.evaluate_construct("cal", orf, ires_seq=s)
    rows.append({"urutan_uji": name, "panjang_nt": len(s), "identitas": e.metrics["ires_ref_identity"],
                 "gerbang": "Lolos" if e.hard_gates["ires_matches_declared_part"] else "Ditolak"})
    print(rows[-1])
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "ires_calibration.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
