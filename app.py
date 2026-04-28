"""AGCT - Human DNA Base Vector Visualization Tool

A lightweight interactive tool for life science researchers to
vectorize and visualize DNA sequences.

Run with: streamlit run app.py
"""
import streamlit as st
import streamlit.components.v1 as components
from pathlib import Path

from core.parsers import detect_and_parse, MAX_SEQUENCES, MAX_SEQ_LENGTH
from core.i18n import t

# ---- Page config ----
st.set_page_config(
    page_title="AGCT - DNA Base Vector Visualization",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded"
)

# ---- Clear cached sidebar collapsed state (one-time) ----
if "sidebar_reset" not in st.session_state:
    st.session_state.sidebar_reset = True
    components.html("""<script>
    try {
        var ls = window.parent.localStorage;
        for (var i = ls.length - 1; i >= 0; i--) {
            var k = ls.key(i);
            if (k && k.toLowerCase().indexOf('sidebar') !== -1) {
                ls.removeItem(k);
            }
        }
    } catch(e) {}
    </script>""", height=0)

# ---- Session state defaults ----
if "lang" not in st.session_state:
    st.session_state.lang = "en"
if "records" not in st.session_state:
    st.session_state.records = []

L = st.session_state.lang

# ---- Custom CSS ----
_base_css = """
<style>
    /* Hide Streamlit footer */
    footer { visibility: hidden; }

    .main-title {
        text-align: center;
        background: linear-gradient(120deg, #1a5276 0%, #2e86c1 50%, #48c9b0 100%);
        -webkit-background-clip: text;
        -webkit-text-fill-color: transparent;
        font-size: 2.5rem;
        font-weight: 800;
        margin-bottom: 0;
    }
    .sub-title {
        text-align: center;
        color: #666;
        font-size: 1.1rem;
        margin-top: 0;
        margin-bottom: 1.5rem;
    }
    .stTabs [data-baseweb="tab-list"] { gap: 4px; }
    .stTabs [data-baseweb="tab"] { padding: 6px 12px; }
    .info-box {
        background: #f0f8ff;
        border-left: 4px solid #2e86c1;
        padding: 12px 16px;
        border-radius: 4px;
        margin-bottom: 1rem;
        font-size: 0.9rem;
    }
"""

# Chinese overrides for Streamlit built-in widget text
_zh_css = """
    /* File uploader: "Drag and drop file here" */
    [data-testid="stFileUploaderDropzoneInstructions"] div span {
        visibility: hidden;
        height: 0;
        display: block;
        overflow: hidden;
    }
    [data-testid="stFileUploaderDropzoneInstructions"] div span::after {
        content: "将文件拖放到此处";
        visibility: visible;
        display: block;
        height: auto;
    }
    /* File uploader: "Limit 200MB per file ..." */
    [data-testid="stFileUploaderDropzoneInstructions"] div small {
        visibility: hidden;
        height: 0;
        display: block;
        overflow: hidden;
    }
    [data-testid="stFileUploaderDropzoneInstructions"] div small::after {
        content: "每个文件最大 200MB · 支持 FASTA, FASTQ, GenBank, TXT";
        visibility: visible;
        display: block;
        height: auto;
        color: rgba(49,51,63,0.6);
    }
    /* File uploader: "Browse files" button */
    [data-testid="stFileUploaderDropzone"] [data-testid="stBaseButton-secondary"] {
        font-size: 0 !important;
    }
    [data-testid="stFileUploaderDropzone"] [data-testid="stBaseButton-secondary"]::after {
        content: "浏览文件";
        font-size: 0.875rem;
    }
"""

st.markdown(_base_css + (_zh_css if L == "zh" else "") + "\n</style>", unsafe_allow_html=True)

# ---- Header with language toggle ----
head_l, head_c, head_r = st.columns([1, 6, 1])
with head_r:
    if st.button(t("lang_switch", L), key="lang_toggle", use_container_width=True):
        st.session_state.lang = "zh" if L == "en" else "en"
        st.rerun()
with head_c:
    st.markdown('<p class="main-title">AGCT</p>', unsafe_allow_html=True)
    st.markdown(f'<p class="sub-title">{t("subtitle", L)}</p>', unsafe_allow_html=True)

# ---- Sidebar: Data Input only ----
input_opts = [t("upload_file", L), t("paste_sequence", L), t("load_example", L)]

with st.sidebar:
    st.header(t("data_input", L))

    input_method = st.radio(t("input_method", L), input_opts, horizontal=True)

    records = []

    if input_method == input_opts[0]:  # Upload
        uploaded = st.file_uploader(
            t("upload_seq_file", L),
            type=["fasta", "fa", "fna", "fastq", "fq", "gb", "gbk", "txt"],
            help=t("upload_help", L)
        )
        if uploaded is not None:
            text = uploaded.read().decode('utf-8', errors='ignore')
            result = detect_and_parse(text)
            records = result.records
            if result.limit_hit:
                st.warning(t("seq_limit_warning", L,
                             max=MAX_SEQUENCES, total=result.total_found))
            if result.truncated_seqs > 0:
                st.warning(t("seq_truncated_warning", L,
                             n=result.truncated_seqs, max=f"{MAX_SEQ_LENGTH:,}"))

    elif input_method == input_opts[1]:  # Paste
        text_input = st.text_area(
            t("paste_dna", L),
            height=200,
            placeholder=">seq1\nATCGATCGATCG...\n>seq2\nGCTAGCTAGCTA..."
        )
        if text_input.strip():
            result = detect_and_parse(text_input)
            records = result.records

    else:  # Load example
        EXAMPLES = {
            t("example_human_genes", L): "human_genes.fasta",
            t("example_viral", L): "viral_sequences.fasta",
            t("example_mito", L): "mitochondrial.fasta",
            t("example_cancer", L): "cancer_genes.fasta",
            t("example_quick", L): "sample.fasta",
        }
        choice = st.selectbox(t("select_example", L), list(EXAMPLES.keys()),
                              key="example_choice")
        example_path = Path(__file__).parent / "examples" / EXAMPLES[choice]
        if example_path.exists():
            text = example_path.read_text()
            result = detect_and_parse(text)
            records = result.records
            st.success(t("loaded_example", L, n=len(records)))
        else:
            st.warning(t("example_not_found", L))

    if records:
        st.session_state.records = records
        st.success(t("parsed_n_seq", L, n=len(records)))
        seq_lens = [len(r.sequence) for r in records]
        st.caption(t("length_range", L,
                      min=f"{min(seq_lens):,}", max=f"{max(seq_lens):,}",
                      total=f"{sum(seq_lens):,}"))

records = st.session_state.records

# ---- Welcome screen ----
if not records:
    st.markdown(t("welcome_html", L), unsafe_allow_html=True)
    st.stop()

# ---- Tabs ----
from tabs.tab_overview import render as render_overview
from tabs.tab_features import render as render_features
from tabs.tab_vectors import render as render_vectors
from tabs.tab_cgr import render as render_cgr
from tabs.tab_kmer import render as render_kmer
from tabs.tab_clustering import render as render_clustering
from tabs.tab_mutations import render as render_mutations
from tabs.tab_embeddings import render as render_embeddings

tab_labels = [
    t("tab_overview", L),
    t("tab_features", L),
    t("tab_vectors", L),
    t("tab_cgr", L),
    t("tab_kmer", L),
    t("tab_clustering", L),
    t("tab_mutations", L),
    t("tab_embeddings", L),
]

tabs = st.tabs(tab_labels)

with tabs[0]:
    render_overview(records, L)
with tabs[1]:
    render_features(records, L)
with tabs[2]:
    render_vectors(records, L)
with tabs[3]:
    render_cgr(records, L)
with tabs[4]:
    render_kmer(records, L)
with tabs[5]:
    render_clustering(records, L)
with tabs[6]:
    render_mutations(records, L)
with tabs[7]:
    render_embeddings(records, L)
