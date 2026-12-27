from src.circrna_pnp.rubric_v21 import (
    evaluate_construct,
    load_antigen_library,
    reverse_translate,
)


def test_hbc_primary_is_go():
    lib = {x["id"]: x for x in load_antigen_library()}
    hbc = lib["HBc_tPA_MITD_pUC57"]
    res = evaluate_construct(hbc["id"], hbc["sequence"])
    assert res.verdict == "GO", f"Expected GO, got {res.verdict} ({res.composite_score}, {res.failed_gates})"
    assert res.composite_score >= 0.70
    assert len(res.failed_gates) == 0


def test_nc3_premature_stop_is_nogo():
    lib = {x["id"]: x for x in load_antigen_library()}
    nc3 = lib["NC3_demo_premature_stop"]
    res = evaluate_construct(nc3["id"], nc3["sequence"])
    assert res.verdict == "NO-GO"
    assert "orf_intact_and_unique_start" in res.failed_gates


def test_batch_all_presets_run_cleanly():
    for item in load_antigen_library():
        orf = item["sequence"] if item["seq_type"] == "DNA" else reverse_translate(item["sequence"])
        res = evaluate_construct(item["id"], orf)
        assert 0.0 <= res.composite_score <= 1.0
        assert len(res.primers["gibson"]) == 4
        assert len(res.primers["validation"]) == 5
        assert "LOCUS" in res.genbank_precursor


def test_shuffled_ires_is_rejected_by_gate():
    import random
    from src.circrna_pnp import rubric_v21 as r
    lib = {i["id"]: i for i in r.load_antigen_library()}
    orf = lib["HBc_tPA_MITD_pUC57"]["sequence"]
    ref = r.load_ires()
    l = list(ref); random.Random(1).shuffle(l)
    res = r.evaluate_construct("ctrl", orf, ires_seq="".join(l))
    assert res.verdict == "NO-GO" and "ires_matches_declared_part" in res.failed_gates
    mut = list(ref); rng = random.Random(2)
    for i in rng.sample(range(len(mut)), 19):  # 10% mutasi titik
        mut[i] = rng.choice([c for c in "ACGT" if c != mut[i]])
    ok = r.evaluate_construct("ok", orf, ires_seq="".join(mut))
    assert ok.hard_gates["ires_matches_declared_part"]
    cvb = r.evaluate_construct("cvb", orf, ires_seq=r.load_ires_cvb3())  # IRES lain: ditolak
    assert not cvb.hard_gates["ires_matches_declared_part"]


def test_live_controls_separate_by_gates():
    from src.circrna_pnp import rubric_v21 as r
    ctr = r.compute_benchmark_controls()
    assert all(c["verdict"] == "GO" for c in ctr if c["role"] == "Kontrol Positif")
    assert all(c["verdict"] == "NO-GO" for c in ctr if c["role"] == "Kontrol Negatif")
