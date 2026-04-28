<h1 align="center">AGCT</h1>
<p align="center"><b>Human DNA Base Vector Visualization Tool</b></p>
<p align="center">人类碱基向量可视化工具</p>

<p align="center">
  <img src="https://img.shields.io/badge/python-3.8%2B-blue" alt="Python">
  <img src="https://img.shields.io/badge/streamlit-1.30%2B-FF4B4B" alt="Streamlit">
  <img src="https://img.shields.io/badge/license-MIT-green" alt="License">
  <img src="https://img.shields.io/badge/lang-EN%20%7C%20%E4%B8%AD%E6%96%87-orange" alt="Bilingual">
</p>

---

## What is AGCT? / AGCT 是什么？

AGCT is a lightweight, interactive tool for life science researchers to **vectorize and visualize DNA sequences**. No programming experience required — double-click to launch, explore your data in seconds.

AGCT 是一个轻量级交互式工具，帮助生命科学研究人员将 **DNA 序列向量化并可视化**。无需编程经验，双击即可启动，数秒内探索你的数据。

## Features / 功能

| Module | Description |
|--------|-------------|
| **Sequence Overview** | Sequence table with length, GC%, description |
| **Sequence Features** | GC content, GC Skew, CpG O/E, Shannon entropy, base composition, codon usage (RSCU) |
| **Vector Space** | 4 encoding methods (K-mer, CGR, One-hot, Physicochemical) + PCA/t-SNE/UMAP dimensionality reduction |
| **CGR Visualization** | Chaos Game Representation scatter + FCGR heatmap |
| **K-mer Analysis** | Single-sequence bar chart + multi-sequence comparison heatmap |
| **Clustering** | Alignment-free hierarchical clustering based on K-mer frequency vectors |
| **Mutation Analysis** | Needleman-Wunsch pairwise alignment, SNV classification (synonymous/missense/nonsense), 6-frame ORF prediction |
| **Embeddings** | Visualize external embedding vectors from DNA foundation models (DNABERT, Nucleotide Transformer, etc.) |

**Other highlights / 其他亮点:**
- Chinese/English bilingual UI with one-click switching / 中英文一键切换
- 5 built-in example datasets (200 sequences each) / 5 个内置示例数据集
- Supports FASTA, FASTQ, GenBank, plain text / 支持多种输入格式
- Handles large datasets (500 sequences, 2Mbp per sequence) / 支持大规模数据
- Double-click launch, no setup required / 双击启动，无需配置

## Quick Start / 快速开始

### Option 1: Double-click launch / 双击启动

**macOS:**
```
Double-click launch_agct.command
```

**Windows:**
```
Double-click launch_agct.bat
```

The script will automatically: check Python, create virtual environment, install dependencies, and open browser.

脚本会自动：检查 Python、创建虚拟环境、安装依赖、打开浏览器。

### Option 2: Manual / 手动运行

```bash
# Clone the repo
git clone https://github.com/YOUR_USERNAME/agct.git
cd agct

# Create virtual environment (recommended)
python3 -m venv .venv
source .venv/bin/activate  # macOS/Linux
# .venv\Scripts\activate   # Windows

# Install dependencies
pip install -r requirements.txt
pip install scipy

# Run
streamlit run app.py
```

## Example Datasets / 示例数据

| Dataset | Description | Sequences |
|---------|-------------|-----------|
| Human Gene Fragments | BRCA1, TP53, EGFR, etc. exon regions | 200 |
| Viral Sequences | SARS-CoV-2, HIV, Influenza, HBV, etc. | 200 |
| Mitochondrial DNA | ND1-ND6, CO1-CO3, CYB across 29 haplogroups | 200 |
| Cancer Hotspot Genes | 8 cancer types (breast, lung, colorectal, etc.) | 200 |
| Quick Demo | Short sequences for quick exploration | 12 |

## Project Structure / 项目结构

```
agct/
├── app.py                  # Main entry point / 主入口
├── core/                   # Core computation modules / 核心计算模块
│   ├── parsers.py          #   Multi-format sequence parser
│   ├── encoders.py         #   DNA vectorization (One-hot, K-mer, CGR, Physicochemical)
│   ├── reducers.py         #   Dimensionality reduction (PCA, t-SNE, UMAP)
│   ├── visualizer.py       #   Plotly chart factory
│   ├── features.py         #   Biological feature calculations
│   ├── clustering.py       #   Alignment-free clustering
│   ├── alignment.py        #   Needleman-Wunsch pairwise alignment
│   ├── codons.py           #   Codon table, ORF prediction, SNV classification
│   └── i18n.py             #   Bilingual translations (130+ keys)
├── tabs/                   # UI tab modules / 界面标签页模块
├── examples/               # Built-in example datasets / 内置示例数据
├── .streamlit/config.toml  # Streamlit configuration
├── launch_agct.command     # macOS double-click launcher
├── launch_agct.bat         # Windows double-click launcher
└── requirements.txt        # Python dependencies
```

## Requirements / 依赖

- Python 3.8+
- streamlit >= 1.30.0
- plotly >= 5.18.0
- numpy >= 1.24.0
- scikit-learn >= 1.3.0
- umap-learn >= 0.5.5
- scipy >= 1.10.0
- pandas >= 2.0.0

## License / 许可证

[MIT License](LICENSE)

## Contributing / 贡献

Issues and pull requests are welcome! / 欢迎提交 Issue 和 Pull Request！
