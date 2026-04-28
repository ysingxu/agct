"""CGR Visualization tab."""
import streamlit as st
from typing import List
from core.parsers import SeqRecord
from core.encoders import cgr_coordinates, cgr_frequency_matrix
from core.visualizer import cgr_scatter, cgr_heatmap
from core.i18n import t


@st.cache_data(show_spinner=False)
def _cgr_coords(sequence: str):
    return cgr_coordinates(sequence)


@st.cache_data(show_spinner=False)
def _cgr_matrix(sequence: str, resolution: int):
    return cgr_frequency_matrix(sequence, resolution)


def render(records: List[SeqRecord], L: str):
    selected = st.selectbox(
        t("select_seq_cgr", L),
        range(len(records)),
        format_func=lambda i: f"{records[i].id} ({len(records[i].sequence):,} bp)",
        key="cgr_seq_sel"
    )
    rec = records[selected]

    col1, col2 = st.columns(2)

    with col1:
        with st.spinner(t("computing_cgr", L)):
            xs, ys = _cgr_coords(rec.sequence)
            fig = cgr_scatter(xs, ys, seq_name=rec.id)
        st.plotly_chart(fig, use_container_width=True)

    with col2:
        res = st.slider(t("heatmap_resolution", L), 3, 8, 5, key="cgr_heat_res")
        with st.spinner(t("computing_fcgr", L)):
            matrix = _cgr_matrix(rec.sequence, res)
            fig_h = cgr_heatmap(matrix, seq_name=rec.id)
        st.plotly_chart(fig_h, use_container_width=True)

    st.markdown(t("cgr_explain_html", L), unsafe_allow_html=True)
