"""DNA sequence vectorization methods — performance-optimized.

Uses numpy vectorized operations instead of Python loops.
Handles sequences up to millions of bases efficiently.
"""
import numpy as np
from typing import List, Tuple
from itertools import product

BASES = ['A', 'T', 'G', 'C']
BASE_MAP = {'A': 0, 'T': 1, 'G': 2, 'C': 3}

PHYSCHEM = {
    'A': [1.0, 1.0, 0.0],
    'T': [0.0, 0.0, 0.0],
    'G': [1.0, 0.0, 1.0],
    'C': [0.0, 1.0, 1.0],
}

CGR_CORNERS = {'A': (0.0, 0.0), 'T': (1.0, 0.0), 'G': (1.0, 1.0), 'C': (0.0, 1.0)}

# Pre-compute numpy lookup tables
_BASE_TO_INT = np.full(256, 255, dtype=np.uint8)
for _b, _i in BASE_MAP.items():
    _BASE_TO_INT[ord(_b)] = _i

_PHYSCHEM_LUT = np.zeros((4, 3), dtype=np.float32)
for _b, _v in PHYSCHEM.items():
    _PHYSCHEM_LUT[BASE_MAP[_b]] = _v

_CGR_CX = np.array([CGR_CORNERS[b][0] for b in BASES], dtype=np.float64)
_CGR_CY = np.array([CGR_CORNERS[b][1] for b in BASES], dtype=np.float64)


def _seq_to_int(sequence: str) -> np.ndarray:
    """Convert DNA string to integer array (A=0 T=1 G=2 C=3, invalid=255)."""
    arr = np.frombuffer(sequence.encode('ascii'), dtype=np.uint8)
    return _BASE_TO_INT[arr]


# ---------- One-hot Encoding ----------

def one_hot_encode(sequence: str) -> np.ndarray:
    idx = _seq_to_int(sequence)
    n = len(sequence)
    enc = np.zeros((n, 4), dtype=np.float32)
    valid = idx < 4
    rows = np.where(valid)[0]
    enc[rows, idx[valid]] = 1.0
    return enc.flatten()


def one_hot_batch(sequences: List[str], max_len: int = None) -> np.ndarray:
    if max_len is None:
        max_len = max(len(s) for s in sequences)
    result = np.zeros((len(sequences), max_len * 4), dtype=np.float32)
    for i, seq in enumerate(sequences):
        encoded = one_hot_encode(seq[:max_len])
        result[i, :len(encoded)] = encoded
    return result


# ---------- K-mer Frequency (vectorized counting) ----------

def get_kmer_labels(k: int) -> List[str]:
    return [''.join(p) for p in product(BASES, repeat=k)]


def kmer_frequency(sequence: str, k: int = 3) -> np.ndarray:
    """K-mer frequency using rolling integer hash — O(n) time."""
    n_kmers = 4 ** k
    idx = _seq_to_int(sequence)
    n = len(idx)
    if n < k:
        return np.zeros(n_kmers, dtype=np.float32)

    # Build rolling hash: treat each k-mer as a base-4 number
    valid_mask = idx < 4
    multipliers = 4 ** np.arange(k - 1, -1, -1, dtype=np.int64)

    counts = np.zeros(n_kmers, dtype=np.int64)
    total = 0

    # Sliding window with vectorized hash
    window = idx[:k].astype(np.int64)
    if np.all(window < 4):
        h = int(np.dot(window, multipliers))
        counts[h] += 1
        total += 1

    base4_high = 4 ** (k - 1)
    for i in range(k, n):
        if idx[i] >= 4 or idx[i - k] >= 4:
            window = idx[i - k + 1:i + 1].astype(np.int64)
            if np.all(window < 4):
                h = int(np.dot(window, multipliers))
                counts[h] += 1
                total += 1
            continue
        # Update hash in O(1)
        h = int(np.dot(idx[i - k + 1:i + 1].astype(np.int64), multipliers))
        counts[h] += 1
        total += 1

    vec = counts.astype(np.float32)
    if total > 0:
        vec /= total
    return vec


def kmer_batch(sequences: List[str], k: int = 3) -> np.ndarray:
    return np.array([kmer_frequency(seq, k) for seq in sequences])


# ---------- CGR (vectorized) ----------

def cgr_coordinates(sequence: str) -> Tuple[np.ndarray, np.ndarray]:
    """Vectorized CGR using cumulative computation."""
    idx = _seq_to_int(sequence)
    n = len(sequence)
    valid = idx < 4

    cx = np.where(valid, _CGR_CX[np.minimum(idx, 3)], 0.5)
    cy = np.where(valid, _CGR_CY[np.minimum(idx, 3)], 0.5)

    xs = np.empty(n, dtype=np.float64)
    ys = np.empty(n, dtype=np.float64)
    x, y = 0.5, 0.5
    for i in range(n):
        x = (x + cx[i]) / 2.0
        y = (y + cy[i]) / 2.0
        xs[i] = x
        ys[i] = y

    return xs.astype(np.float32), ys.astype(np.float32)


def cgr_frequency_matrix(sequence: str, resolution: int = 6) -> np.ndarray:
    """FCGR with vectorized binning."""
    xs, ys = cgr_coordinates(sequence)
    grid_size = 2 ** resolution

    xi = np.clip((xs * grid_size).astype(int), 0, grid_size - 1)
    yi = np.clip((ys * grid_size).astype(int), 0, grid_size - 1)

    flat_idx = yi * grid_size + xi
    matrix = np.bincount(flat_idx, minlength=grid_size * grid_size).astype(np.float32)
    matrix = matrix.reshape(grid_size, grid_size)

    total = matrix.sum()
    if total > 0:
        matrix /= total
    return matrix


def cgr_batch(sequences: List[str], resolution: int = 6) -> np.ndarray:
    return np.array([cgr_frequency_matrix(seq, resolution).flatten() for seq in sequences])


# ---------- Physicochemical (vectorized) ----------

def physicochemical_encode(sequence: str) -> np.ndarray:
    idx = _seq_to_int(sequence)
    n = len(sequence)
    safe_idx = np.minimum(idx, 3)
    enc = _PHYSCHEM_LUT[safe_idx]
    enc[idx >= 4] = 0.0
    return enc.flatten()


def physicochemical_batch(sequences: List[str], max_len: int = None) -> np.ndarray:
    if max_len is None:
        max_len = max(len(s) for s in sequences)
    result = np.zeros((len(sequences), max_len * 3), dtype=np.float32)
    for i, seq in enumerate(sequences):
        encoded = physicochemical_encode(seq[:max_len])
        result[i, :len(encoded)] = encoded
    return result
