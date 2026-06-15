"""Quasi-2D foam T1 prototype around a micro-obstacle.

This is a deliberately small geometric model. Bubble centers define a Voronoi
foam skeleton; a T1 event is detected when the Delaunay/Voronoi adjacency flips.
The model keeps physical quantities explicit: edge length is geometric, while
the graph/event data can later be used by a transformer or PINN surrogate.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle
from scipy.spatial import Delaunay, QhullError, Voronoi


@dataclass
class SimConfig:
    steps: int = 180
    dt: float = 0.035
    drive: float = 0.045
    shear_rate: float = 0.34
    spacing: float = 0.52
    pair_repulsion: float = 0.85
    tether: float = 0.018
    obstacle_center: tuple[float, float] = (0.95, 0.0)
    obstacle_radius: float = 0.45
    obstacle_buffer: float = 0.30
    obstacle_strength: float = 2.8
    box: tuple[float, float, float, float] = (-1.8, 1.45, -1.25, 1.25)
    seed: int = 7


def initial_bubbles(seed: int) -> np.ndarray:
    """Create a compact, slightly disordered patch of bubbles."""
    rng = np.random.default_rng(seed)
    rows = [
        (-1.34, 0.74, 3),
        (-1.58, 0.26, 4),
        (-1.36, -0.24, 4),
        (-1.10, -0.72, 3),
    ]
    pts: list[list[float]] = []
    for x0, y, n in rows:
        for k in range(n):
            pts.append([x0 + 0.48 * k, y])
    p = np.asarray(pts, dtype=float)
    p += rng.normal(scale=0.035, size=p.shape)

    # A few bubbles close to the obstacle make the conformal rearrangement clear.
    extra = np.asarray(
        [
            [-0.15, 0.47],
            [0.03, -0.03],
            [-0.12, -0.50],
        ],
        dtype=float,
    )
    extra += rng.normal(scale=0.02, size=extra.shape)
    return np.vstack([p, extra])


def ghost_points(box: tuple[float, float, float, float], n: int = 9) -> np.ndarray:
    """Fixed exterior points make the Voronoi diagram finite near the patch."""
    xmin, xmax, ymin, ymax = box
    xs = np.linspace(xmin - 0.7, xmax + 0.7, n)
    ys = np.linspace(ymin - 0.7, ymax + 0.7, n)
    pts = []
    for x in xs:
        pts.append([x, ymin - 0.8])
        pts.append([x, ymax + 0.8])
    for y in ys[1:-1]:
        pts.append([xmin - 0.8, y])
        pts.append([xmax + 0.8, y])
    return np.asarray(pts, dtype=float)


def all_points(real: np.ndarray, cfg: SimConfig) -> tuple[np.ndarray, np.ndarray]:
    ghosts = ghost_points(cfg.box)
    labels = np.concatenate([np.ones(len(real), dtype=bool), np.zeros(len(ghosts), dtype=bool)])
    return np.vstack([real, ghosts]), labels


def delaunay_edges(real: np.ndarray) -> set[tuple[int, int]]:
    """Return undirected Delaunay edges among real bubble centers."""
    if len(real) < 3:
        return set()
    try:
        tri = Delaunay(real)
    except QhullError:
        return set()
    edges: set[tuple[int, int]] = set()
    for simplex in tri.simplices:
        for a, b in ((simplex[0], simplex[1]), (simplex[1], simplex[2]), (simplex[2], simplex[0])):
            edges.add(tuple(sorted((int(a), int(b)))))
    return edges


def voronoi_ridge_lengths(real: np.ndarray, cfg: SimConfig) -> dict[tuple[int, int], float]:
    """Length of each finite Voronoi ridge shared by two real bubbles."""
    pts, real_mask = all_points(real, cfg)
    try:
        vor = Voronoi(pts)
    except QhullError:
        return {}

    lengths: dict[tuple[int, int], float] = {}
    for (a, b), rv in zip(vor.ridge_points, vor.ridge_vertices):
        if not (real_mask[a] and real_mask[b]):
            continue
        if -1 in rv or len(rv) != 2:
            continue
        v0, v1 = vor.vertices[rv[0]], vor.vertices[rv[1]]
        length = float(np.linalg.norm(v1 - v0))
        lengths[tuple(sorted((int(a), int(b))))] = length
    return lengths


def obstacle_forces(real: np.ndarray, cfg: SimConfig) -> np.ndarray:
    c = np.asarray(cfg.obstacle_center, dtype=float)
    r = cfg.obstacle_radius
    forces = np.zeros_like(real)
    rel = real - c
    dist = np.linalg.norm(rel, axis=1)
    direction = rel / np.maximum(dist[:, None], 1e-8)
    clearance = dist - r
    active = clearance < cfg.obstacle_buffer
    strength = cfg.obstacle_strength * (cfg.obstacle_buffer - clearance[active])
    forces[active] += strength[:, None] * direction[active]

    inside = clearance < 0.02
    real[inside] = c + direction[inside] * (r + 0.02)
    return forces


def pair_forces(real: np.ndarray, cfg: SimConfig) -> np.ndarray:
    forces = np.zeros_like(real)
    n = len(real)
    for i in range(n):
        for j in range(i + 1, n):
            rij = real[i] - real[j]
            d = float(np.linalg.norm(rij))
            if d < 1e-8:
                continue
            if d < cfg.spacing:
                unit = rij / d
                f = cfg.pair_repulsion * (cfg.spacing - d)
                forces[i] += f * unit
                forces[j] -= f * unit
    return forces


def boundary_forces(real: np.ndarray, cfg: SimConfig) -> np.ndarray:
    xmin, xmax, ymin, ymax = cfg.box
    forces = np.zeros_like(real)
    margin = 0.12
    k = 2.0
    forces[:, 0] += k * np.maximum(xmin + margin - real[:, 0], 0)
    forces[:, 0] -= k * np.maximum(real[:, 0] - xmax + margin, 0)
    forces[:, 1] += k * np.maximum(ymin + margin - real[:, 1], 0)
    forces[:, 1] -= k * np.maximum(real[:, 1] - ymax + margin, 0)
    return forces


def step(real: np.ndarray, reference: np.ndarray, cfg: SimConfig) -> np.ndarray:
    p = real.copy()
    velocity = np.zeros_like(p)
    velocity[:, 0] += cfg.drive
    velocity[:, 0] += cfg.shear_rate * p[:, 1]
    velocity += pair_forces(p, cfg)
    velocity += obstacle_forces(p, cfg)
    velocity += boundary_forces(p, cfg)
    velocity += cfg.tether * (reference - p)
    return p + cfg.dt * velocity


def plot_frame(
    ax: plt.Axes,
    real: np.ndarray,
    cfg: SimConfig,
    title: str,
    highlight_pair: tuple[int, int] | None = None,
) -> None:
    lengths = voronoi_ridge_lengths(real, cfg)
    pts, real_mask = all_points(real, cfg)
    vor = Voronoi(pts)
    xmin, xmax, ymin, ymax = cfg.box

    for (a, b), rv in zip(vor.ridge_points, vor.ridge_vertices):
        if not (real_mask[a] and real_mask[b]):
            continue
        if -1 in rv or len(rv) != 2:
            continue
        v = vor.vertices[rv]
        if np.any(v[:, 0] < xmin - 0.2) or np.any(v[:, 0] > xmax + 0.2):
            continue
        if np.any(v[:, 1] < ymin - 0.2) or np.any(v[:, 1] > ymax + 0.2):
            continue
        pair = tuple(sorted((int(a), int(b))))
        is_short = lengths.get(pair, 99.0) < 0.12
        is_highlight = highlight_pair is not None and pair == tuple(sorted(highlight_pair))
        lw = 2.8 if is_highlight else 2.2 if is_short else 1.1
        color = "#0057b8" if is_highlight else "#1f77b4" if is_short else "0.35"
        ax.plot(v[:, 0], v[:, 1], color=color, lw=lw, alpha=0.9)

    ax.add_patch(
        Circle(
            cfg.obstacle_center,
            cfg.obstacle_radius,
            facecolor="0.78",
            edgecolor="0.35",
            lw=1.2,
            zorder=2,
        )
    )
    ax.scatter(real[:, 0], real[:, 1], s=18, c="#d62728", zorder=3)
    for idx, (x, y) in enumerate(real):
        if idx < 6:
            ax.text(x + 0.025, y + 0.025, str(idx), fontsize=7, color="0.15")

    ax.arrow(-1.55, 1.08, 0.38, 0.0, width=0.006, color="0.25", head_width=0.045)
    ax.arrow(-1.00, -1.08, -0.38, 0.0, width=0.006, color="0.25", head_width=0.045)
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_aspect("equal", adjustable="box")
    ax.set_title(title, fontsize=10)
    ax.set_xticks([])
    ax.set_yticks([])


def simulate(cfg: SimConfig) -> tuple[list[np.ndarray], list[dict[str, object]]]:
    real = initial_bubbles(cfg.seed)
    reference = real.copy()
    frames = [real.copy()]
    events: list[dict[str, object]] = []
    previous_edges = delaunay_edges(real)
    previous_lengths = voronoi_ridge_lengths(real, cfg)

    for step_idx in range(1, cfg.steps + 1):
        real = step(real, reference, cfg)
        frames.append(real.copy())

        edges = delaunay_edges(real)
        lengths = voronoi_ridge_lengths(real, cfg)
        disappeared = sorted(previous_edges - edges)
        appeared = sorted(edges - previous_edges)
        if disappeared or appeared:
            min_pair = min(lengths, key=lengths.get) if lengths else None
            for edge in disappeared:
                events.append(
                    {
                        "step": step_idx,
                        "time": step_idx * cfg.dt,
                        "kind": "edge_disappeared",
                        "edge": edge,
                        "previous_ridge_length": previous_lengths.get(edge, np.nan),
                        "current_shortest_edge": min_pair,
                        "current_shortest_length": lengths.get(min_pair, np.nan) if min_pair else np.nan,
                        "appeared_edges_same_step": appeared,
                    }
                )
            if not disappeared:
                events.append(
                    {
                        "step": step_idx,
                        "time": step_idx * cfg.dt,
                        "kind": "edge_appeared",
                        "edge": appeared[0] if appeared else "",
                        "previous_ridge_length": np.nan,
                        "current_shortest_edge": min_pair,
                        "current_shortest_length": lengths.get(min_pair, np.nan) if min_pair else np.nan,
                        "appeared_edges_same_step": appeared,
                    }
                )
        previous_edges = edges
        previous_lengths = lengths
    return frames, events


def write_events(path: Path, events: list[dict[str, object]]) -> None:
    fieldnames = [
        "step",
        "time",
        "kind",
        "edge",
        "previous_ridge_length",
        "current_shortest_edge",
        "current_shortest_length",
        "appeared_edges_same_step",
    ]
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for event in events:
            writer.writerow(event)


def save_summary_figure(path: Path, frames: list[np.ndarray], cfg: SimConfig) -> None:
    picks = [0, int(0.30 * cfg.steps), int(0.58 * cfg.steps), cfg.steps]
    fig, axes = plt.subplots(1, 4, figsize=(13.0, 3.6), constrained_layout=True)
    for ax, idx in zip(axes, picks):
        plot_frame(ax, frames[idx], cfg, f"step {idx}")
    fig.suptitle("Quasi-2D Voronoi foam: shear-driven T1 candidates near a micro-obstacle", fontsize=12)
    fig.savefig(path, dpi=220)
    plt.close(fig)


def save_first_event_figure(
    path: Path,
    frames: list[np.ndarray],
    events: list[dict[str, object]],
    cfg: SimConfig,
) -> None:
    first = next((e for e in events if e["kind"] == "edge_disappeared"), None)
    if first is None:
        return
    step_idx = int(first["step"])
    edge = first["edge"]
    picks = [0, max(0, step_idx - 2), step_idx, min(len(frames) - 1, step_idx + 4)]
    titles = ["initial", "before T1", "edge flip", "after relaxation"]

    fig, axes = plt.subplots(1, 4, figsize=(13.0, 3.6), constrained_layout=True)
    for ax, idx, title in zip(axes, picks, titles):
        plot_frame(ax, frames[idx], cfg, f"{title}\nstep {idx}", highlight_pair=edge)
    fig.suptitle(
        f"First detected T1 candidate: disappearing edge {edge}, "
        f"previous ridge length = {float(first['previous_ridge_length']):.4f}",
        fontsize=12,
    )
    fig.savefig(path, dpi=220)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", default="outputs/foam_t1_voronoi_demo")
    parser.add_argument("--steps", type=int, default=180)
    parser.add_argument("--seed", type=int, default=7)
    args = parser.parse_args()

    cfg = SimConfig(steps=args.steps, seed=args.seed)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    frames, events = simulate(cfg)
    save_summary_figure(outdir / "foam_t1_voronoi_frames.png", frames, cfg)
    save_first_event_figure(outdir / "foam_t1_first_event.png", frames, events, cfg)
    write_events(outdir / "foam_t1_events.csv", events)

    print(f"saved: {outdir / 'foam_t1_voronoi_frames.png'}")
    print(f"saved: {outdir / 'foam_t1_first_event.png'}")
    print(f"saved: {outdir / 'foam_t1_events.csv'}")
    print(f"events: {len(events)}")
    if events[:5]:
        print("first events:")
        for event in events[:5]:
            print(event)


if __name__ == "__main__":
    main()
