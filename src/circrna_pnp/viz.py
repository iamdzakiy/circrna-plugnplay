"""Peta genetik interaktif (gaya SnapGene/Benchling) untuk prekursor CIRC dan lingkaran hasil splicing."""
from __future__ import annotations

import math
from typing import Dict, List

import plotly.graph_objects as go

PALETTE = {
    "T7_promoter": "#6B7280",
    "Intron_Ana": "#9CA3AF",
    "E2": "#E69F00",
    "HA5": "#CC79A7",
    "AC30": "#56B4E9",
    "IRES": "#0072B2",
    "HA3": "#CC79A7",
    "E1": "#E69F00",
    "ORF": "#009E73",
}
LABELS = {
    "T7_promoter": "T7", "Intron_Ana": "Intron Anabaena", "E2": "E2", "HA5": "HA5", "AC30": "AC30",
    "IRES": "IRES", "HA3": "HA3", "E1": "E1",
}


def _color(name: str) -> str:
    return PALETTE.get(name, PALETTE["ORF"])


def _label(name: str) -> str:
    return LABELS.get(name, "ORF antigen")


def linear_map(segments: List[Dict], title: str = "Prekursor 5′→3′") -> go.Figure:
    """Peta linear: satu bilah per segmen, skala sebanding dengan panjang nukleotida."""
    fig = go.Figure()
    for s in segments:
        fig.add_trace(go.Bar(
            x=[s["length"]], y=[title], orientation="h", name=_label(s["name"]),
            marker=dict(color=_color(s["name"]), line=dict(color="white", width=1.5)),
            text=_label(s["name"]) if s["length"] >= 45 else "", textposition="inside", insidetextanchor="middle",
            hovertemplate=f"<b>{_label(s['name'])}</b><br>{s['start']}–{s['end']} ({s['length']} nt)<extra></extra>",
        ))
    total = sum(s["length"] for s in segments)
    fig.update_layout(barmode="stack", height=170, showlegend=True, legend=dict(orientation="h", y=-0.45),
                      xaxis=dict(title="nt", range=[0, total]), yaxis=dict(showticklabels=False),
                      margin=dict(l=10, r=10, t=10, b=10))
    return fig


def circular_map(segments: List[Dict], title: str = "Lingkaran hasil splicing") -> go.Figure:
    """Peta melingkar: hanya segmen yang berada di dalam lingkaran (tanpa T7 dan intron)."""
    segs = [s for s in segments if s["name"] not in ("T7_promoter", "Intron_Ana")]
    total = sum(s["length"] for s in segs)
    fig = go.Figure()
    start = 0
    for s in segs:
        frac = s["length"] / total
        fig.add_trace(go.Barpolar(
            r=[1], theta=[(start + frac / 2) * 360], width=[frac * 360], base=0.62, name=_label(s["name"]),
            marker=dict(color=_color(s["name"]), line=dict(color="white", width=1)),
            hovertemplate=f"<b>{_label(s['name'])}</b><br>{s['length']} nt<extra></extra>",
        ))
        start += frac
    fig.update_layout(
        polar=dict(hole=0.55, radialaxis=dict(visible=False), angularaxis=dict(visible=False, direction="clockwise", rotation=90)),
        showlegend=True, height=360, margin=dict(l=10, r=10, t=30, b=10), title=dict(text=title, font=dict(size=13)),
        annotations=[dict(text=f"<b>{total} nt</b><br>BSJ: E1|E2", x=0.5, y=0.5, showarrow=False, font=dict(size=14))],
    )
    return fig


def budget_figure(circle_len: int, max_circle: int = 3000) -> go.Figure:
    """Pita anggaran: panjang lingkaran terhadap batas rancangan."""
    ok = circle_len <= max_circle
    fig = go.Figure(go.Bar(x=[circle_len], y=[""], orientation="h", marker_color="#009E73" if ok else "#D55E00",
                           text=f"{circle_len} nt", textposition="inside"))
    fig.add_vline(x=max_circle, line_dash="dash", line_color="#D55E00", annotation_text=f"batas {max_circle} nt")
    fig.update_layout(height=110, xaxis=dict(range=[0, max(max_circle * 1.1, circle_len * 1.05)], title="Panjang lingkaran (nt)"),
                      margin=dict(l=10, r=10, t=20, b=10))
    return fig
