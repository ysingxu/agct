"""External Embeddings Visualization tab (Phase 2).

Load pre-computed embedding vectors (from DNABERT, Nucleotide Transformer, etc.)
and visualize them using existing PCA/t-SNE/UMAP pipeline.
"""
import streamlit as st
import numpy as np
import pandas as pd
from typing import List
from core.parsers import SeqRecord
from core.reducers import reduce_pca, reduce_tsne, reduce_umap
from core.visualizer import scatter_2d, scatter_3d
from core.i18n import t


@st.cache_data(show_spinner=False)
def _reduce_cached(vectors_bytes: bytes, shape: tuple, method: str, n_dims: int, **kwargs):
    vectors = np.frombuffer(vectors_bytes, dtype=np.float32).reshape(shape)
    if method == "PCA":
        return reduce_pca(vectors, n_components=n_dims)
    elif method == "t-SNE":
        return (reduce_tsne(vectors, n_components=n_dims,
                            perplexity=kwargs.get("perplexity", 30)),)
    else:
        return (reduce_umap(vectors, n_components=n_dims,
                            n_neighbors=kwargs.get("n_neighbors", 15),
                            min_dist=kwargs.get("min_dist", 0.1)),)


def render(records: List[SeqRecord], L: str):
    st.markdown(t("emb_intro_html", L), unsafe_allow_html=True)

    uploaded = st.file_uploader(
        t("emb_upload", L),
        type=["npy", "csv", "tsv"],
        help=t("emb_upload_help", L),
        key="emb_upload"
    )

    vectors = None
    labels = [r.id for r in records]

    if uploaded is not None:
        try:
            if uploaded.name.endswith('.npy'):
                vectors = np.load(uploaded).astype(np.float32)
            elif uploaded.name.endswith('.csv'):
                df = pd.read_csv(uploaded, header=None)
                vectors = df.values.astype(np.float32)
            elif uploaded.name.endswith('.tsv'):
                df = pd.read_csv(uploaded, sep='\t', header=None)
                vectors = df.values.astype(np.float32)
        except Exception as e:
            st.error(f"{t('emb_load_error', L)}: {e}")
            return

        if vectors is not None:
            st.success(t("emb_loaded", L, rows=vectors.shape[0], dims=vectors.shape[1]))

            # Handle label mismatch
            if vectors.shape[0] != len(records):
                st.warning(t("emb_mismatch", L,
                             vec_n=vectors.shape[0], seq_n=len(records)))
                labels = [f"vec_{i+1}" for i in range(vectors.shape[0])]
    else:
        st.info(t("emb_waiting", L))
        return

    if vectors is None or vectors.shape[0] < 2:
        st.warning(t("need_2_seq", L))
        return

    # Reduction settings
    col1, col2 = st.columns(2)
    with col1:
        method = st.selectbox(t("dim_reduction", L), ["PCA", "t-SNE", "UMAP"], key="emb_red")
    with col2:
        n_dims = st.radio(t("output_dims", L), [2, 3], horizontal=True, key="emb_dims")

    extra = {}
    if method == "t-SNE":
        extra["perplexity"] = st.slider(t("perplexity", L), 2, 100, 30, key="emb_perp")
    elif method == "UMAP":
        c1, c2 = st.columns(2)
        with c1:
            extra["n_neighbors"] = st.slider(t("n_neighbors", L), 2, 100, 15, key="emb_nn")
        with c2:
            extra["min_dist"] = st.slider(t("min_dist", L), 0.0, 1.0, 0.1, step=0.05, key="emb_md")

    with st.spinner(t("running_method", L, method=method)):
        result = _reduce_cached(vectors.tobytes(), vectors.shape, method, n_dims, **extra)
        if method == "PCA":
            reduced, var_ratio = result
            var_info = " | ".join([f"PC{i+1}: {v:.1%}" for i, v in enumerate(var_ratio)])
            st.caption(f"{t('explained_var', L)}: {var_info}")
        else:
            reduced = result[0]

    title = f"Embedding + {method} ({n_dims}D)"
    if n_dims == 2:
        fig = scatter_2d(reduced, labels, title=title)
    else:
        fig = scatter_3d(reduced, labels, title=title)
    st.plotly_chart(fig, use_container_width=True)

    st.caption(t("original_dim_info", L, dim=vectors.shape[1], target=n_dims, n=vectors.shape[0]))
