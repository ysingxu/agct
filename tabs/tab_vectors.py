"""Vector Space tab with inline settings and caching."""
import streamlit as st
import numpy as np
from typing import List
from core.parsers import SeqRecord
from core.encoders import (
    one_hot_batch, kmer_batch, cgr_batch, physicochemical_batch
)
from core.reducers import reduce_pca, reduce_tsne, reduce_umap
from core.visualizer import scatter_2d, scatter_3d
from core.i18n import t


@st.cache_data(show_spinner=False)
def _encode(sequences: tuple, method: str, **kwargs) -> np.ndarray:
    seqs = list(sequences)
    if method == "kmer":
        return kmer_batch(seqs, k=kwargs.get("k", 3))
    elif method == "cgr":
        return cgr_batch(seqs, resolution=kwargs.get("resolution", 6))
    elif method == "onehot":
        return one_hot_batch(seqs, max_len=kwargs.get("max_len", 500))
    else:
        return physicochemical_batch(seqs, max_len=kwargs.get("max_len", 500))


@st.cache_data(show_spinner=False)
def _reduce(vectors_bytes: bytes, shape: tuple, method: str, n_dims: int, **kwargs):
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
    if len(records) < 2:
        st.warning(t("need_2_seq", L))
        return

    sequences = [r.sequence for r in records]
    labels = [r.id for r in records]

    # Inline settings
    col_s1, col_s2, col_s3 = st.columns(3)
    with col_s1:
        enc_options = ["kmer", "cgr", "onehot", "physchem"]
        enc_labels = [t("kmer_freq", L), t("cgr", L), t("onehot", L), t("physicochemical", L)]
        enc_idx = st.selectbox(t("vec_method", L), range(len(enc_options)),
                               format_func=lambda i: enc_labels[i], key="vec_enc")
        enc_key = enc_options[enc_idx]
    with col_s2:
        if enc_key == "kmer":
            k_value = st.slider(t("kmer_size", L), 2, 6, 3, key="vec_k")
        elif enc_key == "cgr":
            cgr_res = st.slider(t("fcgr_resolution", L), 3, 8, 6, key="vec_cgr_res")
        else:
            max_len = st.number_input(t("max_seq_len", L), 50, 10000, 500, key="vec_maxlen")
    with col_s3:
        reduction = st.selectbox(t("dim_reduction", L), ["PCA", "t-SNE", "UMAP"], key="vec_red")
        n_dims = st.radio(t("output_dims", L), [2, 3], horizontal=True, key="vec_dims")

    # Extra params
    extra = {}
    if reduction == "t-SNE":
        extra["perplexity"] = st.slider(t("perplexity", L), 2, 100, 30, key="vec_perp")
    elif reduction == "UMAP":
        c1, c2 = st.columns(2)
        with c1:
            extra["n_neighbors"] = st.slider(t("n_neighbors", L), 2, 100, 15, key="vec_nn")
        with c2:
            extra["min_dist"] = st.slider(t("min_dist", L), 0.0, 1.0, 0.1, step=0.05, key="vec_md")

    # Compute
    enc_kwargs = {}
    if enc_key == "kmer":
        enc_kwargs["k"] = k_value
    elif enc_key == "cgr":
        enc_kwargs["resolution"] = cgr_res
    else:
        enc_kwargs["max_len"] = max_len

    with st.spinner(t("encoding_seq", L)):
        vectors = _encode(tuple(sequences), enc_key, **enc_kwargs)

    st.caption(t("encoding_info", L, enc=enc_key, dim=vectors.shape[1], n=len(sequences)))

    with st.spinner(t("running_method", L, method=reduction)):
        result = _reduce(vectors.tobytes(), vectors.shape, reduction, n_dims, **extra)
        if reduction == "PCA":
            reduced, var_ratio = result
            var_info = " | ".join([f"PC{i+1}: {v:.1%}" for i, v in enumerate(var_ratio)])
            st.caption(f"{t('explained_var', L)}: {var_info}")
        else:
            reduced = result[0]

    title = f"{enc_labels[enc_idx]} + {reduction} ({n_dims}D)"
    if n_dims == 2:
        fig = scatter_2d(reduced, labels, title=title)
    else:
        fig = scatter_3d(reduced, labels, title=title)
    st.plotly_chart(fig, use_container_width=True)
