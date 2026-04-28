"""Plotly-based interactive visualization for DNA vectors."""
import numpy as np
import plotly.graph_objects as go
import plotly.express as px
from typing import List, Optional


COLORS = px.colors.qualitative.Set2


def scatter_2d(coords: np.ndarray, labels: List[str],
               title: str = "", x_label: str = "Dim 1", y_label: str = "Dim 2",
               color_groups: Optional[List[str]] = None) -> go.Figure:
    """Interactive 2D scatter plot."""
    fig = go.Figure()

    if color_groups is not None:
        unique_groups = list(dict.fromkeys(color_groups))
        color_map = {g: COLORS[i % len(COLORS)] for i, g in enumerate(unique_groups)}
        for group in unique_groups:
            mask = [i for i, g in enumerate(color_groups) if g == group]
            fig.add_trace(go.Scatter(
                x=coords[mask, 0], y=coords[mask, 1],
                mode='markers',
                name=group,
                marker=dict(size=8, color=color_map[group], opacity=0.8),
                text=[labels[i] for i in mask],
                hovertemplate='<b>%{text}</b><br>x: %{x:.4f}<br>y: %{y:.4f}<extra></extra>'
            ))
    else:
        fig.add_trace(go.Scatter(
            x=coords[:, 0], y=coords[:, 1],
            mode='markers',
            marker=dict(size=8, color=COLORS[0], opacity=0.8),
            text=labels,
            hovertemplate='<b>%{text}</b><br>x: %{x:.4f}<br>y: %{y:.4f}<extra></extra>'
        ))

    fig.update_layout(
        title=dict(text=title, x=0.5),
        xaxis_title=x_label, yaxis_title=y_label,
        template='plotly_white',
        height=550,
        margin=dict(l=60, r=30, t=60, b=60),
        legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="right", x=1)
    )
    return fig


def scatter_3d(coords: np.ndarray, labels: List[str],
               title: str = "",
               color_groups: Optional[List[str]] = None) -> go.Figure:
    """Interactive 3D scatter plot."""
    fig = go.Figure()

    if color_groups is not None:
        unique_groups = list(dict.fromkeys(color_groups))
        color_map = {g: COLORS[i % len(COLORS)] for i, g in enumerate(unique_groups)}
        for group in unique_groups:
            mask = [i for i, g in enumerate(color_groups) if g == group]
            fig.add_trace(go.Scatter3d(
                x=coords[mask, 0], y=coords[mask, 1], z=coords[mask, 2],
                mode='markers',
                name=group,
                marker=dict(size=5, color=color_map[group], opacity=0.8),
                text=[labels[i] for i in mask],
                hovertemplate='<b>%{text}</b><br>x: %{x:.4f}<br>y: %{y:.4f}<br>z: %{z:.4f}<extra></extra>'
            ))
    else:
        fig.add_trace(go.Scatter3d(
            x=coords[:, 0], y=coords[:, 1], z=coords[:, 2],
            mode='markers',
            marker=dict(size=5, color=COLORS[0], opacity=0.8),
            text=labels,
            hovertemplate='<b>%{text}</b><br>x: %{x:.4f}<br>y: %{y:.4f}<br>z: %{z:.4f}<extra></extra>'
        ))

    fig.update_layout(
        title=dict(text=title, x=0.5),
        scene=dict(xaxis_title='Dim 1', yaxis_title='Dim 2', zaxis_title='Dim 3'),
        template='plotly_white',
        height=600,
        margin=dict(l=30, r=30, t=60, b=30)
    )
    return fig


def cgr_scatter(xs: np.ndarray, ys: np.ndarray,
                seq_name: str = "", max_points: int = 50000) -> go.Figure:
    """CGR fractal scatter plot for a single sequence."""
    # Downsample for performance if needed
    n = len(xs)
    if n > max_points:
        idx = np.linspace(0, n - 1, max_points, dtype=int)
        xs, ys = xs[idx], ys[idx]
        n = max_points

    # Color by position in sequence (gradient)
    colors = np.arange(n)

    fig = go.Figure(go.Scattergl(
        x=xs, y=ys,
        mode='markers',
        marker=dict(
            size=2,
            color=colors,
            colorscale='Viridis',
            colorbar=dict(title='Position'),
            opacity=0.6
        ),
        hoverinfo='skip'
    ))

    # Add corner labels
    for base, (cx, cy) in [('A', (-0.03, -0.03)), ('T', (1.01, -0.03)),
                             ('G', (1.01, 1.01)), ('C', (-0.03, 1.01))]:
        fig.add_annotation(x=cx, y=cy, text=f'<b>{base}</b>',
                           showarrow=False, font=dict(size=16, color='red'))

    fig.update_layout(
        title=dict(text=f'Chaos Game Representation - {seq_name}', x=0.5),
        xaxis=dict(range=[-0.05, 1.05], scaleanchor='y', constrain='domain'),
        yaxis=dict(range=[-0.05, 1.05]),
        template='plotly_white',
        height=550,
        margin=dict(l=60, r=30, t=60, b=60)
    )
    return fig


def cgr_heatmap(matrix: np.ndarray, seq_name: str = "") -> go.Figure:
    """FCGR frequency heatmap."""
    fig = go.Figure(go.Heatmap(
        z=matrix,
        colorscale='Hot',
        reversescale=True,
        hovertemplate='row: %{y}<br>col: %{x}<br>freq: %{z:.6f}<extra></extra>'
    ))

    fig.update_layout(
        title=dict(text=f'FCGR Frequency Matrix - {seq_name}', x=0.5),
        xaxis=dict(scaleanchor='y', constrain='domain'),
        template='plotly_white',
        height=550,
        margin=dict(l=60, r=30, t=60, b=60)
    )
    return fig


def kmer_bar(frequencies: np.ndarray, kmer_labels: List[str],
             seq_name: str = "", top_n: int = 30) -> go.Figure:
    """Bar chart of top k-mer frequencies."""
    # Sort by frequency and take top N
    sorted_idx = np.argsort(frequencies)[::-1][:top_n]
    top_labels = [kmer_labels[i] for i in sorted_idx]
    top_freqs = frequencies[sorted_idx]

    fig = go.Figure(go.Bar(
        x=top_labels, y=top_freqs,
        marker_color=COLORS[0],
        hovertemplate='<b>%{x}</b><br>frequency: %{y:.4f}<extra></extra>'
    ))

    fig.update_layout(
        title=dict(text=f'Top {top_n} K-mer Frequencies - {seq_name}', x=0.5),
        xaxis_title='K-mer', yaxis_title='Frequency',
        template='plotly_white',
        height=450,
        margin=dict(l=60, r=30, t=60, b=80)
    )
    return fig
