"""Dimensionality reduction for DNA vectors.

Provides PCA, t-SNE, and UMAP for projecting high-dimensional
DNA vectors into 2D or 3D for visualization.
"""
import numpy as np
from sklearn.decomposition import PCA
from sklearn.manifold import TSNE
from sklearn.preprocessing import StandardScaler


def _safe_scale(vectors: np.ndarray) -> np.ndarray:
    """Scale vectors, handling zero-variance columns."""
    scaler = StandardScaler()
    scaled = scaler.fit_transform(vectors)
    scaled = np.nan_to_num(scaled, nan=0.0, posinf=0.0, neginf=0.0)
    return scaled


def reduce_pca(vectors: np.ndarray, n_components: int = 3):
    """PCA dimensionality reduction.

    Returns (reduced_vectors, explained_variance_ratio).
    """
    n_comp = min(n_components, vectors.shape[0], vectors.shape[1])
    scaled = _safe_scale(vectors)
    pca = PCA(n_components=n_comp)
    result = pca.fit_transform(scaled)
    return result, pca.explained_variance_ratio_


def reduce_tsne(vectors: np.ndarray, n_components: int = 2,
                perplexity: float = 30.0, random_state: int = 42):
    """t-SNE dimensionality reduction.

    Returns reduced_vectors.
    """
    n_samples = vectors.shape[0]
    perp = min(perplexity, max(1.0, (n_samples - 1) / 3.0))
    scaled = _safe_scale(vectors)
    tsne = TSNE(
        n_components=n_components,
        perplexity=perp,
        random_state=random_state,
        max_iter=1000
    )
    return tsne.fit_transform(scaled)


def reduce_umap(vectors: np.ndarray, n_components: int = 2,
                n_neighbors: int = 15, min_dist: float = 0.1,
                random_state: int = 42):
    """UMAP dimensionality reduction.

    Returns reduced_vectors.
    """
    import umap
    n_samples = vectors.shape[0]
    n_neigh = min(n_neighbors, max(2, n_samples - 1))
    scaled = _safe_scale(vectors)
    reducer = umap.UMAP(
        n_components=n_components,
        n_neighbors=n_neigh,
        min_dist=min_dist,
        random_state=random_state
    )
    return reducer.fit_transform(scaled)
