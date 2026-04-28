"""K-mer Analysis tab."""
import streamlit as st
import numpy as np
import plotly.graph_objects as go
from typing import List
from core.parsers import SeqRecord
from core.encoders import kmer_frequency, get_kmer_labels
from core.visualizer import kmer_bar
from core.i18n import t


@st.cache_data(show_spinner=False)
def _kmer_freq(sequence: str, k: int):
    return kmer_frequency(sequence, k)


def render(records: List[SeqRecord], L: str):
    col_k1, col_k2 = st.columns([1, 3])
    with col_k1:
        k_val = st.slider(t("kmer_size_analysis", L), 2, 6, 3, key="km_k")
        top_n = st.slider(t("top_n_kmers", L), 10, 64, 30, key="km_topn")
        sel = st.selectbox(t("sequence", L), range(len(records)),
                           format_func=lambda i: records[i].id, key="km_seq")

    with col_k2:
        rec = records[sel]
        labels = get_kmer_labels(k_val)
        freqs = _kmer_freq(rec.sequence, k_val)
        fig = kmer_bar(freqs, labels, seq_name=rec.id, top_n=top_n)
        st.plotly_chart(fig, use_container_width=True)

    if len(records) >= 2:
        st.subheader(t("multi_seq_kmer", L))
        compare_ids = st.multiselect(
            t("select_seq_compare", L),
            range(len(records)),
            default=list(range(min(5, len(records)))),
            format_func=lambda i: records[i].id,
            key="km_compare"
        )
        if len(compare_ids) >= 2:
            labels = get_kmer_labels(k_val)
            all_freqs = np.array([_kmer_freq(records[i].sequence, k_val) for i in compare_ids])
            fig_c = go.Figure(go.Heatmap(
                z=all_freqs,
                x=labels,
                y=[records[i].id for i in compare_ids],
                colorscale='Viridis',
                hovertemplate='Seq: %{y}<br>K-mer: %{x}<br>Freq: %{z:.4f}<extra></extra>'
            ))
            fig_c.update_layout(
                title=dict(text=t("kmer_freq_comparison", L, k=k_val), x=0.5),
                xaxis_title=t("kmer_xaxis", L), yaxis_title=t("sequence", L),
                template='plotly_white',
                height=max(300, 50 + 40 * len(compare_ids)),
                margin=dict(l=100, r=30, t=60, b=80)
            )
            st.plotly_chart(fig_c, use_container_width=True)
