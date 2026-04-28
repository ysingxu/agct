"""Sequence Overview tab."""
import streamlit as st
import numpy as np
import pandas as pd
from typing import List
from core.parsers import SeqRecord
from core.i18n import t


def render(records: List[SeqRecord], L: str):
    df = pd.DataFrame({
        t("col_id", L): [r.id for r in records],
        t("col_length", L): [len(r.sequence) for r in records],
        'GC%': [round(100 * (r.sequence.count('G') + r.sequence.count('C')) / max(len(r.sequence), 1), 1)
                for r in records],
        t("col_desc", L): [r.description[:80] for r in records],
        t("col_preview", L): [r.sequence[:60] + ('...' if len(r.sequence) > 60 else '') for r in records]
    })
    st.dataframe(df, use_container_width=True, height=min(400, 50 + 35 * len(records)))

    col1, col2 = st.columns(2)
    with col1:
        st.metric(t("total_sequences", L), len(records))
    with col2:
        gc_values = [100 * (r.sequence.count('G') + r.sequence.count('C')) / max(len(r.sequence), 1)
                     for r in records]
        st.metric(t("mean_gc", L), f"{np.mean(gc_values):.1f}%")
