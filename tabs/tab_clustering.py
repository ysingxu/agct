"""Clustering tab (Phase 3).

Alignment-free hierarchical clustering based on K-mer vectors.
"""
import streamlit as st
import numpy as np
import plotly.graph_objects as go
import plotly.figure_factory as ff
from typing import List
from core.parsers import SeqRecord
from core.encoders import kmer_batch
from core.clustering import compute_distance_matrix, hierarchical_cluster, linkage_to_dendrogram_coords
from core.i18n import t


@st.cache_data(show_spinner=False)
def _cluster(sequences: tuple, k: int, metric: str, method: str):
    vecs = kmer_batch(list(sequences), k=k)
    dist_mat = compute_distance_matrix(vecs, metric=metric)
    Z, order = hierarchical_cluster(vecs, metric=metric, method=method)
    return vecs, dist_mat, Z, order


def render(records: List[SeqRecord], L: str):
    if len(records) < 2:
        st.warning(t("need_2_seq", L))
        return

    col1, col2, col3 = st.columns(3)
    with col1:
        k = st.slider(t("kmer_k", L), 2, 6, 3, key="clust_k")
    with col2:
        metric = st.selectbox(t("clust_metric", L),
                              ["cosine", "euclidean", "correlation"],
                              key="clust_met")
    with col3:
        method = st.selectbox(t("clust_method", L),
                              ["average", "ward", "complete", "single"],
                              key="clust_meth")
        if method == "ward" and metric != "euclidean":
            st.caption(t("clust_ward_note", L))
            metric = "euclidean"

    sequences = tuple(r.sequence for r in records)
    labels = [r.id for r in records]

    with st.spinner(t("clust_computing", L)):
        vecs, dist_mat, Z, order = _cluster(sequences, k, metric, method)

    col_d, col_h = st.columns([1, 2])

    with col_d:
        st.subheader(t("clust_dendrogram", L))
        # Use plotly figure_factory for dendrogram
        fig_dendro = ff.create_dendrogram(
            vecs, labels=labels,
            distfun=lambda x: compute_distance_matrix(x, metric=metric),
            linkagefun=lambda x: __import__('scipy.cluster.hierarchy', fromlist=['linkage']).linkage(
                __import__('scipy.spatial.distance', fromlist=['squareform']).squareform(x), method=method
            ),
            orientation='left'
        )
        fig_dendro.update_layout(
            height=max(400, 30 * len(records)),
            template='plotly_white',
            margin=dict(l=120, r=20, t=20, b=40),
            xaxis_title=t("clust_distance", L),
        )
        st.plotly_chart(fig_dendro, use_container_width=True)

    with col_h:
        st.subheader(t("clust_dist_matrix", L))
        ordered_labels = [labels[i] for i in order]
        ordered_mat = dist_mat[np.ix_(order, order)]

        fig_heat = go.Figure(go.Heatmap(
            z=ordered_mat,
            x=ordered_labels,
            y=ordered_labels,
            colorscale='RdBu_r',
            hovertemplate='%{y} vs %{x}<br>Distance: %{z:.4f}<extra></extra>'
        ))
        fig_heat.update_layout(
            height=max(400, 30 * len(records)),
            template='plotly_white',
            margin=dict(l=120, r=20, t=20, b=80),
            xaxis=dict(tickangle=-45),
        )
        st.plotly_chart(fig_heat, use_container_width=True)

    st.markdown(t("clust_explain_html", L), unsafe_allow_html=True)
