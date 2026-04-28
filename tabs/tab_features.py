"""Sequence Features tab (Phase 1).

GC Skew, CpG O/E, Shannon Entropy, base composition, codon usage.
"""
import streamlit as st
import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from typing import List
from core.parsers import SeqRecord
from core.features import (
    gc_skew, cumulative_gc_skew, cpg_observed_expected,
    shannon_entropy, sliding_window_gc, base_composition,
    codon_usage, rscu, CODON_TABLE
)
from core.i18n import t


@st.cache_data(show_spinner=False)
def _compute_features(sequence: str, window: int, step: int):
    pos_gc, val_gc = sliding_window_gc(sequence, window, step)
    pos_sk, val_sk = gc_skew(sequence, window, step)
    pos_cum, val_cum = cumulative_gc_skew(sequence)
    pos_cpg, val_cpg = cpg_observed_expected(sequence, window, step)
    pos_ent, val_ent = shannon_entropy(sequence, window, step)
    return {
        "gc": (pos_gc, val_gc),
        "skew": (pos_sk, val_sk),
        "cum_skew": (pos_cum, val_cum),
        "cpg": (pos_cpg, val_cpg),
        "entropy": (pos_ent, val_ent),
    }


def render(records: List[SeqRecord], L: str):
    col1, col2, col3 = st.columns([2, 1, 1])
    with col1:
        sel = st.selectbox(t("sequence", L), range(len(records)),
                           format_func=lambda i: f"{records[i].id} ({len(records[i].sequence):,} bp)",
                           key="feat_seq")
    with col2:
        window = st.slider(t("feat_window", L), 20, 1000, 100, key="feat_win")
    with col3:
        step = st.slider(t("feat_step", L), 1, 100, 10, key="feat_step")

    rec = records[sel]
    feats = _compute_features(rec.sequence, window, step)

    # Multi-panel figure
    fig = make_subplots(
        rows=4, cols=1, shared_xaxes=True,
        subplot_titles=[
            t("feat_gc_content", L),
            t("feat_gc_skew", L),
            t("feat_cpg_oe", L),
            t("feat_entropy", L),
        ],
        vertical_spacing=0.06
    )

    # GC content
    pos, vals = feats["gc"]
    fig.add_trace(go.Scatter(x=pos, y=vals, mode='lines', name='GC%',
                             line=dict(color='#2e86c1', width=1.5)), row=1, col=1)
    fig.add_hline(y=0.5, line_dash="dash", line_color="gray", opacity=0.5, row=1, col=1)

    # GC Skew + cumulative
    pos_s, vals_s = feats["skew"]
    fig.add_trace(go.Scatter(x=pos_s, y=vals_s, mode='lines', name='GC Skew',
                             line=dict(color='#e74c3c', width=1.5)), row=2, col=1)
    fig.add_hline(y=0, line_dash="dash", line_color="gray", opacity=0.5, row=2, col=1)

    # CpG O/E
    pos_c, vals_c = feats["cpg"]
    fig.add_trace(go.Scatter(x=pos_c, y=vals_c, mode='lines', name='CpG O/E',
                             line=dict(color='#27ae60', width=1.5)), row=3, col=1)
    fig.add_hline(y=0.6, line_dash="dash", line_color="orange", opacity=0.7, row=3, col=1,
                  annotation_text=t("cpg_threshold", L))

    # Shannon entropy
    pos_e, vals_e = feats["entropy"]
    fig.add_trace(go.Scatter(x=pos_e, y=vals_e, mode='lines', name='Entropy',
                             line=dict(color='#8e44ad', width=1.5)), row=4, col=1)
    fig.add_hline(y=2.0, line_dash="dash", line_color="gray", opacity=0.5, row=4, col=1,
                  annotation_text=t("max_uniform", L))

    fig.update_layout(
        height=700, template='plotly_white',
        showlegend=False,
        margin=dict(l=60, r=30, t=40, b=40),
    )
    fig.update_xaxes(title_text=t("feat_position", L), row=4, col=1)

    st.plotly_chart(fig, use_container_width=True)

    # Base composition pie + Codon usage
    col_a, col_b = st.columns(2)

    with col_a:
        st.subheader(t("feat_base_comp", L))
        comp = base_composition(rec.sequence)
        fig_pie = go.Figure(go.Pie(
            labels=list(comp.keys()),
            values=[v * 100 for v in comp.values()],
            marker_colors=['#e74c3c', '#3498db', '#2ecc71', '#f39c12'],
            textinfo='label+percent',
            hovertemplate='%{label}: %{value:.1f}%<extra></extra>'
        ))
        fig_pie.update_layout(height=300, margin=dict(l=20, r=20, t=20, b=20))
        st.plotly_chart(fig_pie, use_container_width=True)

    with col_b:
        st.subheader(t("feat_codon_usage", L))
        frame = st.radio(t("feat_reading_frame", L), [0, 1, 2], horizontal=True, key="feat_frame")
        rscu_vals = rscu(rec.sequence, frame=frame)
        if rscu_vals:
            codons_sorted = sorted(rscu_vals.keys())
            vals_sorted = [rscu_vals[c] for c in codons_sorted]
            aa_labels = [f"{c} ({CODON_TABLE.get(c, '?')})" for c in codons_sorted]

            colors = ['#e74c3c' if v > 1.5 else '#3498db' if v < 0.5 else '#95a5a6'
                       for v in vals_sorted]
            fig_rscu = go.Figure(go.Bar(
                x=aa_labels, y=vals_sorted,
                marker_color=colors,
                hovertemplate='%{x}<br>RSCU: %{y:.2f}<extra></extra>'
            ))
            fig_rscu.add_hline(y=1.0, line_dash="dash", line_color="gray")
            fig_rscu.update_layout(
                height=300, template='plotly_white',
                xaxis=dict(tickangle=-90, tickfont=dict(size=8)),
                yaxis_title=t("rscu_yaxis", L),
                margin=dict(l=50, r=20, t=20, b=100)
            )
            st.plotly_chart(fig_rscu, use_container_width=True)

    # Explanatory box
    st.markdown(t("feat_explain_html", L), unsafe_allow_html=True)
