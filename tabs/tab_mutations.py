"""Mutation Analysis tab (Phase 4).

Pairwise alignment, mutation detection, ORF prediction, SNV classification.
"""
import streamlit as st
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from typing import List
from core.parsers import SeqRecord
from core.alignment import quick_diff
from core.codons import find_orfs, classify_snv, translate, CODON_TABLE, AA_NAMES
from core.i18n import t


@st.cache_data(show_spinner=False)
def _align(seq1: str, seq2: str, max_len: int):
    return quick_diff(seq1, seq2, max_len=max_len)


@st.cache_data(show_spinner=False)
def _find_orfs(sequence: str, min_codons: int):
    return find_orfs(sequence, min_length=min_codons)


def render(records: List[SeqRecord], L: str):
    mode = st.radio(t("mut_mode", L),
                    [t("mut_mode_align", L), t("mut_mode_orf", L)],
                    horizontal=True, key="mut_mode")

    if mode == t("mut_mode_align", L):
        _render_alignment(records, L)
    else:
        _render_orf(records, L)


def _render_alignment(records: List[SeqRecord], L: str):
    if len(records) < 2:
        st.warning(t("mut_need_2", L))
        return

    col1, col2, col3 = st.columns([2, 2, 1])
    with col1:
        ref_idx = st.selectbox(t("mut_ref_seq", L), range(len(records)),
                               format_func=lambda i: records[i].id, key="mut_ref")
    with col2:
        query_idx = st.selectbox(t("mut_query_seq", L), range(len(records)),
                                  format_func=lambda i: records[i].id,
                                  index=min(1, len(records) - 1), key="mut_query")
    with col3:
        max_len = st.number_input(t("mut_max_len", L), 100, 10000, 2000, key="mut_maxlen")

    if ref_idx == query_idx:
        st.info(t("mut_same_seq", L))
        return

    ref_seq = records[ref_idx].sequence
    query_seq = records[query_idx].sequence

    with st.spinner(t("mut_aligning", L)):
        a1, a2, mutations = _align(ref_seq, query_seq, max_len)

    # Summary stats
    mismatches = sum(1 for m in mutations if m['type'] == 'mismatch')
    insertions = sum(1 for m in mutations if m['type'] == 'insertion')
    deletions = sum(1 for m in mutations if m['type'] == 'deletion')
    matches = sum(1 for m in mutations if m['type'] == 'match')
    identity = matches / max(len(mutations), 1) * 100

    c1, c2, c3, c4 = st.columns(4)
    c1.metric(t("mut_identity", L), f"{identity:.1f}%")
    c2.metric(t("mut_mismatches", L), mismatches)
    c3.metric(t("mut_insertions", L), insertions)
    c4.metric(t("mut_deletions", L), deletions)

    # Mutation position plot
    non_match = [m for m in mutations if m['type'] != 'match']
    if non_match:
        type_colors = {'mismatch': '#e74c3c', 'insertion': '#2ecc71', 'deletion': '#3498db'}
        fig = go.Figure()
        for mtype, color in type_colors.items():
            pts = [m for m in non_match if m['type'] == mtype]
            if pts:
                fig.add_trace(go.Scatter(
                    x=[m['align_pos'] for m in pts],
                    y=[mtype] * len(pts),
                    mode='markers',
                    name=mtype,
                    marker=dict(size=6, color=color, symbol='square'),
                    hovertemplate='pos %{x}: %{text}<extra></extra>',
                    text=[f"{m['ref_base']}→{m['query_base']}" for m in pts]
                ))
        fig.update_layout(
            title=dict(text=t("mut_position_map", L), x=0.5),
            xaxis_title=t("feat_position", L),
            template='plotly_white',
            height=250,
            margin=dict(l=80, r=30, t=40, b=40),
        )
        st.plotly_chart(fig, use_container_width=True)

    # Alignment preview (first 200 positions)
    preview_len = min(200, len(a1))
    st.subheader(t("mut_alignment_preview", L))
    # Show in chunks of 60
    lines = []
    for i in range(0, preview_len, 60):
        chunk1 = a1[i:i + 60]
        chunk2 = a2[i:i + 60]
        mid = ''.join('|' if c1 == c2 and c1 != '-' else ' ' for c1, c2 in zip(chunk1, chunk2))
        lines.append(f"Ref   {i+1:>5}  {chunk1}")
        lines.append(f"            {mid}")
        lines.append(f"Query {i+1:>5}  {chunk2}")
        lines.append("")
    st.code('\n'.join(lines), language=None)

    # SNV classification (if mismatches exist)
    if mismatches > 0:
        st.subheader(t("mut_snv_class", L))
        frame = st.radio(t("feat_reading_frame", L), [0, 1, 2], horizontal=True, key="mut_frame")
        # Classify mismatches in reading frame context
        snv_data = []
        for m in mutations:
            if m['type'] != 'mismatch':
                continue
            pos = m['ref_pos'] - 1  # 0-based
            codon_start = pos - (pos % 3) if frame == 0 else pos - ((pos - frame) % 3)
            if codon_start < 0:
                codon_start = 0
            ref_codon = ref_seq[codon_start:codon_start + 3] if codon_start + 3 <= len(ref_seq) else ''
            # Build mutant codon
            offset = pos - codon_start
            if len(ref_codon) == 3 and 0 <= offset < 3:
                mut_codon = list(ref_codon)
                mut_codon[offset] = m['query_base']
                mut_codon = ''.join(mut_codon)
                cls = classify_snv(ref_codon, mut_codon)
                ref_aa = CODON_TABLE.get(ref_codon, '?')
                mut_aa = CODON_TABLE.get(mut_codon, '?')
                snv_data.append({
                    t("mut_col_pos", L): m['ref_pos'],
                    t("mut_col_ref", L): f"{ref_codon} ({AA_NAMES.get(ref_aa, ref_aa)})",
                    t("mut_col_mut", L): f"{mut_codon} ({AA_NAMES.get(mut_aa, mut_aa)})",
                    t("mut_col_change", L): f"{m['ref_base']}→{m['query_base']}",
                    t("mut_col_class", L): cls,
                })
        if snv_data:
            st.dataframe(pd.DataFrame(snv_data), use_container_width=True)


def _render_orf(records: List[SeqRecord], L: str):
    col1, col2 = st.columns([3, 1])
    with col1:
        sel = st.selectbox(t("sequence", L), range(len(records)),
                           format_func=lambda i: records[i].id, key="orf_seq")
    with col2:
        min_codons = st.number_input(t("mut_min_orf", L), 10, 500, 30, key="orf_min")

    rec = records[sel]
    orfs = _find_orfs(rec.sequence, min_codons)

    if not orfs:
        st.info(t("mut_no_orf", L))
        return

    st.caption(t("mut_orf_found", L, n=len(orfs)))

    # ORF map visualization
    fig = go.Figure()
    frame_y = {'+1': 3, '+2': 2, '+3': 1, '-1': -1, '-2': -2, '-3': -3}
    colors = {'+1': '#e74c3c', '+2': '#e67e22', '+3': '#f1c40f',
              '-1': '#3498db', '-2': '#2ecc71', '-3': '#9b59b6'}

    for orf in orfs:
        y = frame_y.get(orf['frame'], 0)
        fig.add_trace(go.Scatter(
            x=[orf['start'], orf['end'], orf['end'], orf['start'], orf['start']],
            y=[y - 0.3, y - 0.3, y + 0.3, y + 0.3, y - 0.3],
            fill='toself',
            fillcolor=colors.get(orf['frame'], '#95a5a6'),
            line=dict(width=1, color='rgba(0,0,0,0.3)'),
            name=orf['frame'],
            showlegend=False,
            hovertemplate=(
                f"Frame: {orf['frame']}<br>"
                f"Position: {orf['start']}-{orf['end']}<br>"
                f"Length: {orf['length_bp']} bp ({orf['length_codons']} codons)<extra></extra>"
            )
        ))

    fig.add_hline(y=0, line_color="gray", line_width=2)
    fig.update_layout(
        title=dict(text=t("mut_orf_map", L), x=0.5),
        xaxis_title=t("feat_position", L),
        yaxis=dict(
            tickvals=list(frame_y.values()),
            ticktext=list(frame_y.keys()),
            title=t("feat_reading_frame", L),
        ),
        template='plotly_white',
        height=400,
        margin=dict(l=60, r=30, t=40, b=40),
    )
    st.plotly_chart(fig, use_container_width=True)

    # ORF table
    orf_df = pd.DataFrame([{
        t("feat_reading_frame", L): o['frame'],
        t("mut_col_pos", L): f"{o['start']}-{o['end']}",
        'bp': o['length_bp'],
        t("mut_codons", L): o['length_codons'],
        t("mut_protein_preview", L): o['protein'][:30] + ('...' if len(o['protein']) > 30 else ''),
    } for o in orfs])
    st.dataframe(orf_df, use_container_width=True)
