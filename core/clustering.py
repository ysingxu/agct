"""Distance matrix and hierarchical clustering for alignment-free analysis."""
import numpy as np
from typing import List, Tuple
from scipy.spatial.distance import pdist, squareform
from scipy.cluster.hierarchy import linkage, leaves_list


def compute_distance_matrix(vectors: np.ndarray, metric: str = "cosine") -> np.ndarray:
    """Compute pairwise distance matrix.
    Supported metrics: cosine, euclidean, correlation, manhattan.
    """
    condensed = pdist(vectors, metric=metric)
    return squareform(condensed)


def hierarchical_cluster(vectors: np.ndarray, metric: str = "cosine",
                         method: str = "average") -> Tuple[np.ndarray, np.ndarray]:
    """Perform hierarchical clustering.
    Returns (linkage_matrix, ordered_indices).
    """
    condensed = pdist(vectors, metric=metric)
    Z = linkage(condensed, method=method)
    order = leaves_list(Z)
    return Z, order


def linkage_to_dendrogram_coords(Z: np.ndarray, labels: List[str],
                                  orientation: str = "left"):
    """Convert scipy linkage matrix to plottable line segments.
    Returns (icoords, dcoords, ordered_labels) for Plotly rendering.
    """
    from scipy.cluster.hierarchy import dendrogram as scipy_dendro
    result = scipy_dendro(Z, labels=labels, orientation=orientation, no_plot=True)
    return result['icoord'], result['dcoord'], result['ivl']
