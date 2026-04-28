"""Internationalization module for AGCT.

Provides Chinese/English translations with a simple t() lookup function.
"""
from typing import Dict

TRANSLATIONS: Dict[str, Dict[str, str]] = {
    # ---- Page / Header ----
    "subtitle": {
        "en": "Human DNA Base Vector Visualization Tool",
        "zh": "人类碱基向量可视化工具",
    },

    # ---- Language toggle ----
    "lang_switch": {
        "en": "中文",
        "zh": "English",
    },

    # ---- Sidebar: Data Input ----
    "data_input": {
        "en": "Data Input",
        "zh": "数据输入",
    },
    "input_method": {
        "en": "Input method",
        "zh": "输入方式",
    },
    "upload_file": {
        "en": "Upload file",
        "zh": "上传文件",
    },
    "paste_sequence": {
        "en": "Paste sequence",
        "zh": "粘贴序列",
    },
    "load_example": {
        "en": "Load example",
        "zh": "加载示例",
    },
    "select_example": {
        "en": "Select example dataset",
        "zh": "选择示例数据集",
    },
    "example_human_genes": {
        "en": "Human Gene Fragments (200 seqs)",
        "zh": "人类基因片段 (200 条)",
    },
    "example_viral": {
        "en": "Viral Sequences (200 seqs)",
        "zh": "病毒序列 (200 条)",
    },
    "example_mito": {
        "en": "Mitochondrial DNA (200 seqs)",
        "zh": "线粒体 DNA (200 条)",
    },
    "example_cancer": {
        "en": "Cancer Hotspot Genes (200 seqs)",
        "zh": "癌症热点基因 (200 条)",
    },
    "example_quick": {
        "en": "Quick Demo (12 seqs)",
        "zh": "快速演示 (12 条)",
    },
    "upload_seq_file": {
        "en": "Upload sequence file",
        "zh": "上传序列文件",
    },
    "upload_help": {
        "en": "Supports FASTA, FASTQ, GenBank, plain text",
        "zh": "支持 FASTA、FASTQ、GenBank、纯文本格式",
    },
    "paste_dna": {
        "en": "Paste DNA sequences",
        "zh": "粘贴 DNA 序列",
    },
    "loaded_example": {
        "en": "Loaded example: {n} sequences",
        "zh": "已加载示例：{n} 条序列",
    },
    "example_not_found": {
        "en": "Example file not found. Please upload or paste sequences.",
        "zh": "未找到示例文件，请上传文件或粘贴序列。",
    },
    "parsed_n_seq": {
        "en": "Parsed {n} sequences",
        "zh": "已解析 {n} 条序列",
    },
    "length_range": {
        "en": "Length range: {min} - {max} bp | Total: {total} bp",
        "zh": "长度范围：{min} - {max} bp | 总计：{total} bp",
    },

    # ---- Sidebar: Encoding Settings ----
    "encoding_settings": {
        "en": "Encoding Settings",
        "zh": "编码设置",
    },
    "vec_method": {
        "en": "Vectorization method",
        "zh": "向量化方法",
    },
    "vec_help": {
        "en": (
            "K-mer: count frequency of all k-length subsequences (fixed-dim, works with any length)\n\n"
            "CGR: fractal mapping into 2D space (good for long sequences)\n\n"
            "One-hot: each base as 4D binary vector (best for short, equal-length sequences)\n\n"
            "Physicochemical: encode by biological properties (purine/pyrimidine, amino/keto, H-bond strength)"
        ),
        "zh": (
            "K-mer：统计所有 k 长度子序列的出现频率（固定维度，适用于任意长度）\n\n"
            "CGR：混沌博弈表示，将序列分形映射到二维空间（适合长序列）\n\n"
            "One-hot：每个碱基编码为 4 维二进制向量（适合等长短序列）\n\n"
            "理化性质：按生物学属性编码（嘌呤/嘧啶、氨基/酮基、氢键强度）"
        ),
    },
    "kmer_freq": {
        "en": "K-mer Frequency",
        "zh": "K-mer 频率",
    },
    "cgr": {
        "en": "CGR (Chaos Game Representation)",
        "zh": "CGR（混沌博弈表示）",
    },
    "onehot": {
        "en": "One-hot Encoding",
        "zh": "One-hot 编码",
    },
    "physicochemical": {
        "en": "Physicochemical Properties",
        "zh": "理化性质编码",
    },
    "kmer_size": {
        "en": "K-mer size (k)",
        "zh": "K-mer 长度 (k)",
    },
    "kmer_size_help": {
        "en": "k=3: 64 features, k=4: 256, k=5: 1024, k=6: 4096",
        "zh": "k=3：64 维特征，k=4：256 维，k=5：1024 维，k=6：4096 维",
    },
    "fcgr_resolution": {
        "en": "FCGR resolution",
        "zh": "FCGR 分辨率",
    },
    "fcgr_res_help": {
        "en": "Grid size = 2^resolution. Higher = finer detail but slower",
        "zh": "网格大小 = 2^分辨率。越高细节越精细，但速度越慢",
    },
    "max_seq_len": {
        "en": "Max sequence length (truncate/pad)",
        "zh": "最大序列长度（截断/填充）",
    },
    "max_seq_len_help": {
        "en": "Sequences will be truncated or zero-padded to this length",
        "zh": "序列将被截断或零填充到该长度",
    },

    # ---- Sidebar: Reduction Settings ----
    "reduction_settings": {
        "en": "Reduction Settings",
        "zh": "降维设置",
    },
    "dim_reduction": {
        "en": "Dimensionality reduction",
        "zh": "降维算法",
    },
    "dim_reduction_help": {
        "en": "PCA: fast, linear | t-SNE: local structure | UMAP: fast, global+local",
        "zh": "PCA：快速、线性 | t-SNE：局部结构 | UMAP：快速、全局+局部",
    },
    "dim_reduction_help_cgr": {
        "en": "Applied to FCGR frequency vectors",
        "zh": "应用于 FCGR 频率向量",
    },
    "output_dims": {
        "en": "Output dimensions",
        "zh": "输出维度",
    },

    # ---- Welcome box ----
    "welcome_html": {
        "en": """
    <div class="info-box">
    <b>Welcome to AGCT!</b> Upload a sequence file, paste sequences, or load an example to get started.
    <br><br>
    <b>Supported formats:</b> FASTA (.fasta, .fa, .fna), FASTQ (.fastq, .fq), GenBank (.gb, .gbk), Plain text (.txt)
    <br><br>
    <b>Vectorization methods:</b>
    <ul>
    <li><b>K-mer Frequency</b> - count frequency of all k-length subsequences, producing a fixed-dimensional vector regardless of sequence length</li>
    <li><b>CGR</b> - Chaos Game Representation, a fractal mapping that reveals hidden patterns in DNA sequences</li>
    <li><b>One-hot</b> - each base encoded as a 4D binary vector [A,T,G,C]</li>
    <li><b>Physicochemical</b> - encode by biological properties: purine/pyrimidine, amino/keto, H-bond strength</li>
    </ul>
    </div>
    """,
        "zh": """
    <div class="info-box">
    <b>欢迎使用 AGCT！</b> 请上传序列文件、粘贴序列或加载示例数据以开始使用。
    <br><br>
    <b>支持的格式：</b>FASTA (.fasta, .fa, .fna)、FASTQ (.fastq, .fq)、GenBank (.gb, .gbk)、纯文本 (.txt)
    <br><br>
    <b>向量化方法：</b>
    <ul>
    <li><b>K-mer 频率</b> - 统计所有 k 长度子序列的出现频率，无论序列长度均产生固定维度的向量</li>
    <li><b>CGR</b> - 混沌博弈表示，一种分形映射方法，可揭示 DNA 序列中隐藏的结构模式</li>
    <li><b>One-hot</b> - 每个碱基编码为 4 维二进制向量 [A,T,G,C]</li>
    <li><b>理化性质</b> - 按生物学属性编码：嘌呤/嘧啶、氨基/酮基、氢键强度</li>
    </ul>
    </div>
    """,
    },

    # ---- Tabs ----
    "tab_overview": {
        "en": "Sequence Overview",
        "zh": "序列概览",
    },
    "tab_vectors": {
        "en": "Vector Space",
        "zh": "向量空间",
    },
    "tab_cgr": {
        "en": "CGR Visualization",
        "zh": "CGR 可视化",
    },
    "tab_kmer": {
        "en": "K-mer Analysis",
        "zh": "K-mer 分析",
    },

    # ---- Overview tab ----
    "col_id": {
        "en": "ID",
        "zh": "序列 ID",
    },
    "col_length": {
        "en": "Length (bp)",
        "zh": "长度 (bp)",
    },
    "col_desc": {
        "en": "Description",
        "zh": "描述",
    },
    "col_preview": {
        "en": "Preview",
        "zh": "序列预览",
    },
    "total_sequences": {
        "en": "Total sequences",
        "zh": "序列总数",
    },
    "mean_gc": {
        "en": "Mean GC%",
        "zh": "平均 GC%",
    },

    # ---- Vector Space tab ----
    "need_2_seq": {
        "en": "Need at least 2 sequences for vector space visualization.",
        "zh": "至少需要 2 条序列才能进行向量空间可视化。",
    },
    "encoding_seq": {
        "en": "Encoding sequences...",
        "zh": "正在编码序列...",
    },
    "running_method": {
        "en": "Running {method}...",
        "zh": "正在运行 {method}...",
    },
    "explained_var": {
        "en": "Explained variance",
        "zh": "解释方差",
    },

    # ---- CGR tab ----
    "load_seq_for_cgr": {
        "en": "Load sequences to view CGR.",
        "zh": "请先加载序列以查看 CGR 可视化。",
    },
    "select_seq_cgr": {
        "en": "Select sequence for CGR",
        "zh": "选择序列查看 CGR",
    },
    "heatmap_resolution": {
        "en": "Heatmap resolution",
        "zh": "热力图分辨率",
    },
    "computing_cgr": {
        "en": "Computing CGR...",
        "zh": "正在计算 CGR...",
    },
    "computing_fcgr": {
        "en": "Computing FCGR matrix...",
        "zh": "正在计算 FCGR 矩阵...",
    },
    "cgr_explain_html": {
        "en": """
        <div class="info-box">
        <b>Chaos Game Representation (CGR)</b> maps each DNA base to a corner of a unit square
        (A=bottom-left, T=bottom-right, G=top-right, C=top-left). Starting from the center,
        each step moves halfway toward the corner of the current base. The resulting fractal
        pattern reveals hidden structural patterns in DNA sequences. The heatmap (FCGR) shows
        the frequency distribution in the CGR space.
        </div>
        """,
        "zh": """
        <div class="info-box">
        <b>混沌博弈表示 (CGR)</b> 将每个 DNA 碱基映射到单位正方形的一个角
        (A=左下, T=右下, G=右上, C=左上)。从中心点出发，每一步向当前碱基对应的角移动一半距离。
        由此产生的分形图案可以揭示 DNA 序列中隐藏的结构模式。热力图 (FCGR) 显示的是
        CGR 空间中的频率分布。
        </div>
        """,
    },

    # ---- K-mer tab ----
    "load_seq_for_kmer": {
        "en": "Load sequences to view k-mer analysis.",
        "zh": "请先加载序列以查看 K-mer 分析。",
    },
    "kmer_size_analysis": {
        "en": "K-mer size",
        "zh": "K-mer 长度",
    },
    "top_n_kmers": {
        "en": "Top N k-mers",
        "zh": "前 N 个 K-mer",
    },
    "sequence": {
        "en": "Sequence",
        "zh": "序列",
    },
    "multi_seq_kmer": {
        "en": "Multi-Sequence K-mer Comparison",
        "zh": "多序列 K-mer 对比",
    },
    "select_seq_compare": {
        "en": "Select sequences to compare",
        "zh": "选择要对比的序列",
    },

    # ---- Features tab (Phase 1) ----
    "tab_features": {
        "en": "Sequence Features",
        "zh": "序列特征",
    },
    "feat_window": {
        "en": "Window size",
        "zh": "窗口大小",
    },
    "feat_step": {
        "en": "Step size",
        "zh": "步长",
    },
    "feat_gc_content": {
        "en": "GC Content",
        "zh": "GC 含量",
    },
    "feat_gc_skew": {
        "en": "GC Skew (G-C)/(G+C)",
        "zh": "GC 偏移 (G-C)/(G+C)",
    },
    "feat_cpg_oe": {
        "en": "CpG Observed/Expected",
        "zh": "CpG 观察值/期望值",
    },
    "feat_entropy": {
        "en": "Shannon Entropy",
        "zh": "香农信息熵",
    },
    "feat_position": {
        "en": "Position (bp)",
        "zh": "位置 (bp)",
    },
    "feat_base_comp": {
        "en": "Base Composition",
        "zh": "碱基组成",
    },
    "feat_codon_usage": {
        "en": "Codon Usage Bias (RSCU)",
        "zh": "密码子使用偏好 (RSCU)",
    },
    "feat_reading_frame": {
        "en": "Reading frame",
        "zh": "阅读框",
    },
    "feat_explain_html": {
        "en": """
        <div class="info-box">
        <b>GC Skew</b> = (G-C)/(G+C) detects strand asymmetry and replication origins.
        <b>CpG O/E</b> > 0.6 with GC% > 50% indicates CpG islands (promoter regions, epigenetic regulation).
        <b>Shannon Entropy</b>: max=2.0 (uniform); low values indicate repetitive/low-complexity regions.
        <b>RSCU</b> (Relative Synonymous Codon Usage): >1.0 = preferred codon, <1.0 = avoided codon.
        </div>
        """,
        "zh": """
        <div class="info-box">
        <b>GC 偏移</b> = (G-C)/(G+C) 用于检测链不对称性和复制起始位点。
        <b>CpG O/E</b> > 0.6 且 GC% > 50% 表示 CpG 岛（启动子区域，表观遗传调控相关）。
        <b>香农信息熵</b>：最大值=2.0（均匀分布）；低值表示重复/低复杂度区域。
        <b>RSCU</b>（相对同义密码子使用度）：>1.0 = 偏好密码子，<1.0 = 回避密码子。
        </div>
        """,
    },

    # ---- Clustering tab (Phase 3) ----
    "tab_clustering": {
        "en": "Clustering",
        "zh": "聚类分析",
    },
    "clust_metric": {
        "en": "Distance metric",
        "zh": "距离度量",
    },
    "clust_method": {
        "en": "Linkage method",
        "zh": "连接方法",
    },
    "clust_ward_note": {
        "en": "Ward method requires Euclidean distance, auto-switched.",
        "zh": "Ward 方法要求欧氏距离，已自动切换。",
    },
    "clust_computing": {
        "en": "Computing clusters...",
        "zh": "正在计算聚类...",
    },
    "clust_dendrogram": {
        "en": "Dendrogram",
        "zh": "聚类树状图",
    },
    "clust_dist_matrix": {
        "en": "Distance Matrix",
        "zh": "距离矩阵",
    },
    "clust_distance": {
        "en": "Distance",
        "zh": "距离",
    },
    "clust_explain_html": {
        "en": """
        <div class="info-box">
        <b>Alignment-free clustering</b> based on K-mer frequency vectors.
        No multiple sequence alignment needed — sequences are compared purely by their
        k-mer composition, which is orders of magnitude faster than traditional phylogenetics.
        This approach is validated for species classification and outbreak tracing (KMAP, Genome Research 2025).
        </div>
        """,
        "zh": """
        <div class="info-box">
        <b>无比对聚类分析</b>，基于 K-mer 频率向量。
        无需多序列比对，纯粹根据 K-mer 组成比较序列，速度比传统系统发育分析快数个数量级。
        该方法已在物种分类和传染病溯源中得到验证（KMAP, Genome Research 2025）。
        </div>
        """,
    },

    # ---- Mutations tab (Phase 4) ----
    "tab_mutations": {
        "en": "Mutation Analysis",
        "zh": "突变分析",
    },
    "mut_mode": {
        "en": "Analysis mode",
        "zh": "分析模式",
    },
    "mut_mode_align": {
        "en": "Pairwise Alignment",
        "zh": "双序列比对",
    },
    "mut_mode_orf": {
        "en": "ORF Prediction",
        "zh": "ORF 预测",
    },
    "mut_need_2": {
        "en": "Need at least 2 sequences for alignment.",
        "zh": "至少需要 2 条序列才能进行比对。",
    },
    "mut_ref_seq": {
        "en": "Reference sequence",
        "zh": "参考序列",
    },
    "mut_query_seq": {
        "en": "Query sequence",
        "zh": "查询序列",
    },
    "mut_max_len": {
        "en": "Max align length",
        "zh": "最大比对长度",
    },
    "mut_same_seq": {
        "en": "Please select two different sequences.",
        "zh": "请选择两条不同的序列。",
    },
    "mut_aligning": {
        "en": "Aligning sequences...",
        "zh": "正在比对序列...",
    },
    "mut_identity": {
        "en": "Identity",
        "zh": "一致性",
    },
    "mut_mismatches": {
        "en": "Mismatches",
        "zh": "错配",
    },
    "mut_insertions": {
        "en": "Insertions",
        "zh": "插入",
    },
    "mut_deletions": {
        "en": "Deletions",
        "zh": "缺失",
    },
    "mut_position_map": {
        "en": "Mutation Position Map",
        "zh": "突变位置图谱",
    },
    "mut_alignment_preview": {
        "en": "Alignment Preview",
        "zh": "比对预览",
    },
    "mut_snv_class": {
        "en": "SNV Classification",
        "zh": "SNV 分类",
    },
    "mut_col_pos": {
        "en": "Position",
        "zh": "位置",
    },
    "mut_col_ref": {
        "en": "Reference Codon",
        "zh": "参考密码子",
    },
    "mut_col_mut": {
        "en": "Mutant Codon",
        "zh": "突变密码子",
    },
    "mut_col_change": {
        "en": "Base Change",
        "zh": "碱基变化",
    },
    "mut_col_class": {
        "en": "Classification",
        "zh": "分类",
    },
    "mut_min_orf": {
        "en": "Min ORF (codons)",
        "zh": "最小 ORF（密码子数）",
    },
    "mut_no_orf": {
        "en": "No ORFs found with current settings.",
        "zh": "当前设置下未找到 ORF。",
    },
    "mut_orf_found": {
        "en": "Found {n} ORFs",
        "zh": "找到 {n} 个 ORF",
    },
    "mut_orf_map": {
        "en": "ORF Map (6 Reading Frames)",
        "zh": "ORF 图谱（6 个阅读框）",
    },
    "mut_codons": {
        "en": "Codons",
        "zh": "密码子数",
    },
    "mut_protein_preview": {
        "en": "Protein Preview",
        "zh": "蛋白质预览",
    },

    # ---- Embeddings tab (Phase 2) ----
    "tab_embeddings": {
        "en": "Embeddings",
        "zh": "嵌入向量",
    },
    "emb_intro_html": {
        "en": """
        <div class="info-box">
        <b>External Embedding Visualization</b> — load pre-computed vectors from DNA foundation models
        (DNABERT, Nucleotide Transformer, Hyena DNA, etc.) and visualize them in 2D/3D.
        Export embeddings as .npy or .csv from your model, then upload here.
        </div>
        """,
        "zh": """
        <div class="info-box">
        <b>外部嵌入向量可视化</b> — 加载 DNA 基础模型（DNABERT、Nucleotide Transformer、Hyena DNA 等）
        预计算的嵌入向量，并在 2D/3D 空间中可视化。
        从模型中导出嵌入为 .npy 或 .csv 文件，然后上传到这里。
        </div>
        """,
    },
    "emb_upload": {
        "en": "Upload embedding vectors",
        "zh": "上传嵌入向量文件",
    },
    "emb_upload_help": {
        "en": "Supported: .npy (numpy), .csv, .tsv — each row is one sequence's embedding vector",
        "zh": "支持格式：.npy (numpy)、.csv、.tsv — 每行为一条序列的嵌入向量",
    },
    "emb_load_error": {
        "en": "Failed to load file",
        "zh": "文件加载失败",
    },
    "emb_loaded": {
        "en": "Loaded {rows} vectors, {dims} dimensions",
        "zh": "已加载 {rows} 个向量，{dims} 维",
    },
    "emb_mismatch": {
        "en": "Vector count ({vec_n}) does not match sequence count ({seq_n}). Using generic labels.",
        "zh": "向量数量 ({vec_n}) 与序列数量 ({seq_n}) 不匹配，将使用通用标签。",
    },
    "emb_waiting": {
        "en": "Upload an embedding file (.npy / .csv / .tsv) to visualize.",
        "zh": "请上传嵌入文件 (.npy / .csv / .tsv) 以开始可视化。",
    },

    # ---- Shared parameter labels ----
    "perplexity": {
        "en": "Perplexity",
        "zh": "困惑度 (Perplexity)",
    },
    "n_neighbors": {
        "en": "n_neighbors",
        "zh": "近邻数 (n_neighbors)",
    },
    "min_dist": {
        "en": "min_dist",
        "zh": "最小距离 (min_dist)",
    },
    "kmer_k": {
        "en": "K-mer k",
        "zh": "K-mer k 值",
    },
    "kmer_freq_comparison": {
        "en": "{k}-mer Frequency Comparison",
        "zh": "{k}-mer 频率对比",
    },
    "kmer_xaxis": {
        "en": "K-mer",
        "zh": "K-mer",
    },
    "cpg_threshold": {
        "en": "CpG island threshold",
        "zh": "CpG 岛阈值",
    },
    "max_uniform": {
        "en": "Max (uniform)",
        "zh": "最大值（均匀分布）",
    },
    "rscu_yaxis": {
        "en": "RSCU",
        "zh": "RSCU",
    },
    "original_dim_info": {
        "en": "Original dim: {dim} → {target}D | n={n}",
        "zh": "原始维度: {dim} → {target}D | n={n}",
    },
    "encoding_info": {
        "en": "Encoding: {enc} | dim={dim} | n={n}",
        "zh": "编码: {enc} | dim={dim} | n={n}",
    },

    # ---- Large-file warnings ----
    "seq_limit_warning": {
        "en": "Showing first {max} of {total} sequences found. Adjust MAX_SEQUENCES in parsers.py for more.",
        "zh": "共发现 {total} 条序列，已加载前 {max} 条。如需更多请调整 parsers.py 中 MAX_SEQUENCES。",
    },
    "seq_truncated_warning": {
        "en": "{n} sequence(s) truncated to {max} bp.",
        "zh": "{n} 条序列已截断至 {max} bp。",
    },
}


def t(key: str, lang: str = "en", **kwargs) -> str:
    """Look up a translated string.

    Args:
        key: translation key
        lang: "en" or "zh"
        **kwargs: format parameters (e.g. n=5)
    """
    entry = TRANSLATIONS.get(key, {})
    text = entry.get(lang, entry.get("en", f"[{key}]"))
    if kwargs:
        text = text.format(**kwargs)
    return text
