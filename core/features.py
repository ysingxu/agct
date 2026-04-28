"""Sequence biological feature calculations — numpy vectorized.

All sliding window functions use numpy array operations
instead of Python character-by-character loops.
Handles 1M+ base sequences efficiently.
"""
import numpy as np
from typing import Tuple
from collections import Counter
from itertools import product as iterproduct

# Pre-build lookup: ASCII byte -> base index (A=0 T=1 G=2 C=3, other=255)
_BYTE_TO_BASE = np.full(256, 255, dtype=np.uint8)
_BYTE_TO_BASE[ord('A')] = 0
_BYTE_TO_BASE[ord('T')] = 1
_BYTE_TO_BASE[ord('G')] = 2
_BYTE_TO_BASE[ord('C')] = 3

# GC mask: G=1 C=1 else 0
_IS_G = np.zeros(256, dtype=np.uint8)
_IS_G[ord('G')] = 1
_IS_C = np.zeros(256, dtype=np.uint8)
_IS_C[ord('C')] = 1


def _seq_bytes(sequence: str) -> np.ndarray:
    return np.frombuffer(sequence.encode('ascii'), dtype=np.uint8)


def sliding_window_gc(sequence: str, window: int = 100, step: int = 10) -> Tuple[np.ndarray, np.ndarray]:
    """GC content with numpy cumsum for O(n) performance."""
    b = _seq_bytes(sequence)
    n = len(b)
    if n < window:
        window = n
    gc = _IS_G[b].astype(np.float64) + _IS_C[b].astype(np.float64)
    cs = np.concatenate([[0], np.cumsum(gc)])

    starts = np.arange(0, n - window + 1, step)
    ends = starts + window
    gc_vals = (cs[ends] - cs[starts]) / window
    positions = starts + window // 2
    return positions, gc_vals.astype(np.float32)


def gc_skew(sequence: str, window: int = 100, step: int = 10) -> Tuple[np.ndarray, np.ndarray]:
    """GC Skew = (G-C)/(G+C) with numpy cumsum."""
    b = _seq_bytes(sequence)
    n = len(b)
    if n < window:
        window = n
    g_arr = _IS_G[b].astype(np.float64)
    c_arr = _IS_C[b].astype(np.float64)
    g_cs = np.concatenate([[0], np.cumsum(g_arr)])
    c_cs = np.concatenate([[0], np.cumsum(c_arr)])

    starts = np.arange(0, n - window + 1, step)
    ends = starts + window
    g_sum = g_cs[ends] - g_cs[starts]
    c_sum = c_cs[ends] - c_cs[starts]
    total = g_sum + c_sum
    skew = np.divide(g_sum - c_sum, total, out=np.zeros_like(total), where=total > 0)
    positions = starts + window // 2
    return positions, skew.astype(np.float32)


def cumulative_gc_skew(sequence: str) -> Tuple[np.ndarray, np.ndarray]:
    """Cumulative GC skew with numpy."""
    b = _seq_bytes(sequence)
    vals = np.zeros(len(b), dtype=np.float64)
    vals[b == ord('G')] = 1.0
    vals[b == ord('C')] = -1.0
    cum = np.cumsum(vals)
    return np.arange(len(b)), cum.astype(np.float32)


def cpg_observed_expected(sequence: str, window: int = 200, step: int = 20) -> Tuple[np.ndarray, np.ndarray]:
    """CpG O/E with vectorized dinucleotide counting."""
    b = _seq_bytes(sequence)
    n = len(b)
    if n < window:
        window = n

    c_arr = _IS_C[b].astype(np.float64)
    g_arr = _IS_G[b].astype(np.float64)

    # CG dinucleotide: position i where b[i]='C' and b[i+1]='G'
    cg_arr = np.zeros(n, dtype=np.float64)
    if n > 1:
        cg_arr[:-1] = (b[:-1] == ord('C')).astype(np.float64) * (b[1:] == ord('G')).astype(np.float64)

    c_cs = np.concatenate([[0], np.cumsum(c_arr)])
    g_cs = np.concatenate([[0], np.cumsum(g_arr)])
    cg_cs = np.concatenate([[0], np.cumsum(cg_arr)])

    starts = np.arange(0, n - window + 1, step)
    ends = starts + window

    c_sum = c_cs[ends] - c_cs[starts]
    g_sum = g_cs[ends] - g_cs[starts]
    cg_sum = cg_cs[ends] - cg_cs[starts]

    freq_c = c_sum / window
    freq_g = g_sum / window
    freq_cg = cg_sum / np.maximum(window - 1, 1)
    expected = freq_c * freq_g
    oe = np.divide(freq_cg, expected, out=np.zeros_like(expected), where=expected > 0)

    positions = starts + window // 2
    return positions, oe.astype(np.float32)


def shannon_entropy(sequence: str, window: int = 100, step: int = 10) -> Tuple[np.ndarray, np.ndarray]:
    """Shannon entropy with numpy cumsum per base."""
    b = _seq_bytes(sequence)
    n = len(b)
    if n < window:
        window = n

    # Cumsum for each base
    base_cs = {}
    for base_char in [ord('A'), ord('T'), ord('G'), ord('C')]:
        arr = (b == base_char).astype(np.float64)
        base_cs[base_char] = np.concatenate([[0], np.cumsum(arr)])

    starts = np.arange(0, n - window + 1, step)
    ends = starts + window
    positions = starts + window // 2

    entropy = np.zeros(len(starts), dtype=np.float64)
    for base_char in [ord('A'), ord('T'), ord('G'), ord('C')]:
        cs = base_cs[base_char]
        counts = cs[ends] - cs[starts]
        p = counts / window
        # -p * log2(p), safe for p=0
        contrib = np.where(p > 0, -p * np.log2(p), 0.0)
        entropy += contrib

    return positions, entropy.astype(np.float32)


def base_composition(sequence: str) -> dict:
    """Base composition via numpy."""
    b = _seq_bytes(sequence)
    n = max(len(b), 1)
    return {
        'A': float(np.sum(b == ord('A'))) / n,
        'T': float(np.sum(b == ord('T'))) / n,
        'G': float(np.sum(b == ord('G'))) / n,
        'C': float(np.sum(b == ord('C'))) / n,
    }


# ---------- Codon Usage Bias ----------

CODON_TABLE = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}


def codon_usage(sequence: str, frame: int = 0) -> dict:
    counts = Counter()
    for i in range(frame, len(sequence) - 2, 3):
        codon = sequence[i:i + 3]
        if len(codon) == 3 and all(b in 'ATGC' for b in codon):
            counts[codon] += 1
    return dict(counts)


def rscu(sequence: str, frame: int = 0) -> dict:
    usage = codon_usage(sequence, frame)
    aa_groups = {}
    for codon, aa in CODON_TABLE.items():
        if aa == '*':
            continue
        aa_groups.setdefault(aa, []).append(codon)

    rscu_vals = {}
    for aa, codons in aa_groups.items():
        total = sum(usage.get(c, 0) for c in codons)
        n_syn = len(codons)
        expected = total / n_syn if n_syn > 0 else 0
        for c in codons:
            obs = usage.get(c, 0)
            rscu_vals[c] = obs / expected if expected > 0 else 0.0
    return rscu_vals
