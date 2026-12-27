from fastapi.testclient import TestClient

from src.circrna_pnp import rubric_v21 as r
from src.circrna_pnp.api import app
from src.circrna_pnp.gibson import clean_dna, revcomp
from src.circrna_pnp.viz import circular_map, linear_map

client = TestClient(app)


def _hbc():
    return {a["id"]: a for a in r.load_antigen_library()}[r.PRIMARY_ANTIGEN]["sequence"]


def test_budget_matches_gate():
    b = r.plug_and_play_budget()
    assert b["fixed_nt"] == 279 and b["max_orf_nt"] == 2721 and b["max_residues"] == 906
    ok = r.evaluate_construct("ok", _hbc())
    assert ok.hard_gates["circle_length_within_limit"]
    # ORF tepat di batas lolos, satu kodon lebih panjang gagal
    base = "ATG" + "GCC" * ((b["max_orf_nt"] - 6) // 3) + "TAA"
    assert len(base) == b["max_orf_nt"]
    assert r.evaluate_construct("edge", base).hard_gates["circle_length_within_limit"]
    over = "ATG" + "GCC" * ((b["max_orf_nt"] - 3) // 3) + "TAA"
    e = r.evaluate_construct("over", over)
    assert not e.hard_gates["circle_length_within_limit"] and e.verdict == "NO-GO"


def test_gibson_overlaps_match_precursor():
    e = r.evaluate_construct("hbc", _hbc())
    seg = {s["name"]: s for s in e.segments}
    prec = e.precursor_dna
    ires_start = seg["IRES"]["start"] - 1
    ha3_start = seg["HA3"]["start"] - 1
    ins_f = {p["Nama"]: p for p in e.primers["gibson"]}["Gibson_Insert_F"]["Urutan (5'->3')"]
    ins_r = {p["Nama"]: p for p in e.primers["gibson"]}["Gibson_Insert_R"]["Urutan (5'->3')"]
    assert ins_f[:22].upper() == prec[ires_start - 22:ires_start]
    assert revcomp(ins_r[:22]) == prec[ha3_start:ha3_start + 22]


def test_primers_have_thermo_fields():
    e = r.evaluate_construct("hbc", _hbc())
    for rows in e.primers.values():
        for p in rows:
            assert 40 < p["Tm Bind (°C)"] < 80
            assert "Hairpin dG (kcal/mol)" in p


def test_api_evaluate_and_controls():
    res = client.post("/evaluate", json={"name": "hbc", "sequence": _hbc(), "seq_type": "DNA"}).json()
    assert res["verdict"] == "GO" and res["circle_len"] == 1065
    ctr = client.get("/controls").json()
    assert len(ctr) == 7 and all(c["concordant"] for c in ctr)
    assert client.get("/budget").json()["max_orf_nt"] == 2721
    assert client.post("/evaluate", json={"sequence": "AT", "seq_type": "DNA"}).status_code == 422


def test_maps_render():
    e = r.evaluate_construct("hbc", _hbc())
    assert len(linear_map(e.segments).data) == len(e.segments)
    assert len(circular_map(e.segments).data) == len(e.segments) - 2
