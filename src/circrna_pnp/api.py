"""Antarmuka pemrograman (FastAPI) untuk platform circRNA plug-and-play."""
from __future__ import annotations

from functools import lru_cache
from typing import List, Optional

from fastapi import FastAPI, HTTPException
from pydantic import BaseModel, Field

from . import rubric_v21 as r
from .gibson import clean_dna

app = FastAPI(title="circRNA Plug-and-Play API", version="2.1",
              description="Evaluasi GO/NO-GO Rubrik v2.1, kontrol positif/negatif, anggaran panjang, dan primer.")


class EvaluateRequest(BaseModel):
    name: str = Field("custom", description="Nama antigen")
    sequence: str = Field(..., description="ORF DNA (ATG...stop) atau protein, sesuai seq_type")
    seq_type: str = Field("DNA", pattern="^(DNA|PROTEIN)$")
    chassis: str = Field("Kandidat Utama (Ekson 11/11, Lengan 19 nt)")


def _orf(req: EvaluateRequest) -> str:
    seq = "".join(c for c in req.sequence if not c.isspace())
    if req.seq_type == "PROTEIN":
        return r.reverse_translate(seq)
    dna = clean_dna(seq)
    if len(dna) < 9:
        raise HTTPException(422, "Urutan DNA terlalu pendek")
    return dna


@app.get("/health")
def health() -> dict:
    return {"status": "ok", "viennarna": r.HAS_VIENNARNA}


@app.get("/antigens")
def antigens() -> List[dict]:
    return [{"id": a["id"], "name": a["name"], "category": a["category"], "seq_type": a["seq_type"]} for a in r.load_antigen_library()]


@app.get("/chassis")
def chassis() -> List[str]:
    return list(r.get_chassis_presets().keys())


@app.get("/budget")
def budget(chassis: Optional[str] = None) -> dict:
    """Ruang ORF yang tersedia: batas lingkaran dikurangi unsur tetap."""
    try:
        return r.plug_and_play_budget(chassis) if chassis else r.plug_and_play_budget()
    except KeyError:
        raise HTTPException(404, "Chassis tidak dikenal")


@app.post("/evaluate")
def evaluate(req: EvaluateRequest) -> dict:
    try:
        e = r.evaluate_construct(req.name, _orf(req), chassis_name=req.chassis)
    except KeyError:
        raise HTTPException(404, "Chassis tidak dikenal")
    return {
        "antigen": e.antigen_name, "chassis": e.chassis_name, "verdict": e.verdict, "composite_score": e.composite_score,
        "orf_len": e.orf_len, "circle_len": e.circle_len, "precursor_len": e.precursor_len, "sha256_lock": e.sha256_lock,
        "hard_gates": e.hard_gates, "failed_gates": e.failed_gates, "subscores": e.subscores, "metrics": e.metrics,
        "segments": e.segments, "primers": e.primers, "folding_backend": e.folding_backend,
        "limitations": e.methodological_limitations,
    }


@lru_cache(maxsize=4)
def _controls(seed: int) -> tuple:
    return tuple(r.compute_benchmark_controls(seed=seed))


@app.get("/controls")
def controls(seed: int = 20260101) -> List[dict]:
    """Kontrol positif/negatif dihitung ulang dengan mesin aktif, lengkap dengan hasil yang diharapkan."""
    exp = {"PC": ("GO", ""), "NC1": ("NO-GO", "exon_base"), "NC2": ("NO-GO", "ires_matches"), "NC3": ("NO-GO", "orf_"),
           "NC4": ("NO-GO", "intron_identical"), "NC5": ("NO-GO", "homology_arm")}
    out = []
    for c in _controls(seed):
        code = c["name"].split(":")[0]
        verdict, gate = exp["PC"] if code.startswith("PC") else exp[code]
        ok = c["verdict"] == verdict and (not gate or any(gate in g for g in c["failed_gates"]))
        out.append({**c, "code": code, "expected": verdict, "expected_gate": gate or None, "concordant": ok})
    return out
