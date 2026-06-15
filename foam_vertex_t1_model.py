"""Quasi-2D dry-foam vertex model for a T1 rearrangement near an obstacle.

The model is intentionally local: four neighbouring bubbles are represented by
their Plateau network. Equal line tension drives the network toward 120-degree
junctions, imposed shear/compression drives one film to collapse, and a T1
event explicitly switches the connectivity. This is a cleaner starting point
for PINN/graph-transformer work than a diffuse-interface phase-field model.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import PillowWriter
from matplotlib.patches import Circle
from scipy.optimize import least_squares


Array = np.ndarray


@dataclass
class VertexConfig:
    frames: int = 120
    gamma_line: float = 1.0
    obstacle_center: tuple[float, float] = (0.34, 0.0)
    obstacle_radius: float = 0.27
    film_clearance: float = 0.025
    obstacle_penalty: float = 5000.0
    t1_threshold: float = 0.070
    t1_seed_length: float = 0.090
    t1_cooldown: int = 8
    compression: float = 0.70
    shear: float = 0.72
    outdir: str = "outputs/foam_vertex_t1_model"


@dataclass
class State:
    topology: str
    nodes: Array
    anchors: Array
    frame: int
    strain: float
    t1_done: bool = False


def base_anchors() -> Array:
    # Upper-left, lower-left, upper-right, lower-right far-field film endpoints.
    return np.asarray(
        [
            [-1.15, 0.64],
            [-1.15, -0.64],
            [0.86, 0.64],
            [0.86, -0.64],
        ],
        dtype=float,
    )


def deformed_anchors(strain: float, cfg: VertexConfig) -> Array:
    """Prescribed quasi-static boundary deformation.

    A mixed compression/shear path makes the initially horizontal film shrink.
    The right endpoints remain near the obstacle, like the micro-obstacle in
    Fig. 2e constraining the local rearrangement.
    """
    a = base_anchors()
    y = a[:, 1]
    side = np.sign(a[:, 0])
    a[:, 0] -= cfg.compression * strain * side
    a[:, 0] += cfg.shear * strain * y
    a[:, 1] *= 1.0 + 0.08 * strain
    return a


def edges_for(topology: str) -> list[tuple[str, int, int]]:
    """Return edges as (kind, internal node index, anchor/node index).

    In topology H, the central film connects left and right Plateau vertices.
    In topology V, the central film connects top and bottom Plateau vertices.
    """
    if topology == "H":
        return [
            ("anchor", 0, 0),
            ("anchor", 0, 1),
            ("node", 0, 1),
            ("anchor", 1, 2),
            ("anchor", 1, 3),
        ]
    if topology == "V":
        return [
            ("anchor", 0, 0),
            ("anchor", 0, 2),
            ("node", 0, 1),
            ("anchor", 1, 1),
            ("anchor", 1, 3),
        ]
    raise ValueError(f"unknown topology {topology!r}")


def central_edge(topology: str) -> tuple[int, int]:
    return (0, 1)


def segment_distance_to_point(a: Array, b: Array, p: Array) -> float:
    ab = b - a
    denom = float(np.dot(ab, ab))
    if denom <= 1e-14:
        return float(np.linalg.norm(p - a))
    t = float(np.clip(np.dot(p - a, ab) / denom, 0.0, 1.0))
    closest = a + t * ab
    return float(np.linalg.norm(p - closest))


def unpack(x: Array) -> Array:
    return np.asarray(x, dtype=float).reshape(2, 2)


def edge_endpoints(nodes: Array, anchors: Array, edge: tuple[str, int, int]) -> tuple[Array, Array]:
    kind, i, j = edge
    if kind == "anchor":
        return nodes[i], anchors[j]
    return nodes[i], nodes[j]


def line_energy(nodes: Array, anchors: Array, topology: str, cfg: VertexConfig) -> float:
    total = 0.0
    for edge in edges_for(topology):
        a, b = edge_endpoints(nodes, anchors, edge)
        total += cfg.gamma_line * float(np.linalg.norm(a - b))
    return total


def obstacle_energy(nodes: Array, anchors: Array, topology: str, cfg: VertexConfig) -> float:
    c = np.asarray(cfg.obstacle_center, dtype=float)
    r = cfg.obstacle_radius + cfg.film_clearance
    penalty = 0.0

    for p in nodes:
        gap = float(np.linalg.norm(p - c) - r)
        if gap < 0:
            penalty += cfg.obstacle_penalty * gap * gap

    for edge in edges_for(topology):
        a, b = edge_endpoints(nodes, anchors, edge)
        gap = segment_distance_to_point(a, b, c) - r
        if gap < 0:
            penalty += cfg.obstacle_penalty * gap * gap
    return penalty


def total_energy(x: Array, anchors: Array, topology: str, strain: float, cfg: VertexConfig) -> float:
    nodes = unpack(x)
    return (
        line_energy(nodes, anchors, topology, cfg)
        + obstacle_energy(nodes, anchors, topology, cfg)
    )


def force_balance_vector(x: Array, anchors: Array, topology: str, cfg: VertexConfig) -> Array:
    """Plateau-node force balance plus optional obstacle barrier residuals."""
    nodes = unpack(x)
    residuals: list[float] = []

    for node_idx in range(len(nodes)):
        vecs = incident_vectors(nodes, anchors, topology, node_idx)
        if len(vecs) == 3:
            force = np.sum(vecs, axis=0)
            residuals.extend([float(force[0]), float(force[1])])

    c = np.asarray(cfg.obstacle_center, dtype=float)
    r = cfg.obstacle_radius + cfg.film_clearance
    scale = np.sqrt(cfg.obstacle_penalty)
    for p in nodes:
        gap = float(np.linalg.norm(p - c) - r)
        residuals.append(scale * min(gap, 0.0))
    for edge in edges_for(topology):
        a, b = edge_endpoints(nodes, anchors, edge)
        gap = segment_distance_to_point(a, b, c) - r
        residuals.append(scale * min(gap, 0.0))
    return np.asarray(residuals, dtype=float)


def relax(nodes: Array, anchors: Array, topology: str, strain: float, cfg: VertexConfig) -> tuple[Array, float, float]:
    result = least_squares(
        force_balance_vector,
        nodes.reshape(-1),
        args=(anchors, topology, cfg),
        method="trf",
        max_nfev=800,
        xtol=1e-12,
        ftol=1e-12,
        gtol=1e-12,
    )
    relaxed = unpack(result.x)
    residual = float(np.linalg.norm(force_balance_vector(result.x, anchors, topology, cfg)))
    return relaxed, total_energy(result.x, anchors, topology, strain, cfg), residual


def incident_vectors(nodes: Array, anchors: Array, topology: str, node_idx: int) -> list[Array]:
    vectors = []
    p = nodes[node_idx]
    for edge in edges_for(topology):
        kind, i, j = edge
        if kind == "anchor":
            if i != node_idx:
                continue
            q = anchors[j]
        else:
            if i == node_idx:
                q = nodes[j]
            elif j == node_idx:
                q = nodes[i]
            else:
                continue
        v = q - p
        norm = float(np.linalg.norm(v))
        if norm > 1e-12:
            vectors.append(v / norm)
    return vectors


def plateau_residual(nodes: Array, anchors: Array, topology: str) -> float:
    residuals = []
    for i in range(len(nodes)):
        vecs = incident_vectors(nodes, anchors, topology, i)
        if len(vecs) == 3:
            residuals.append(float(np.linalg.norm(np.sum(vecs, axis=0))))
    return float(np.mean(residuals)) if residuals else np.nan


def central_length(nodes: Array) -> float:
    i, j = central_edge("H")
    return float(np.linalg.norm(nodes[i] - nodes[j]))


def obstacle_penetration(nodes: Array, anchors: Array, topology: str, cfg: VertexConfig) -> float:
    c = np.asarray(cfg.obstacle_center, dtype=float)
    r = cfg.obstacle_radius + cfg.film_clearance
    max_penetration = 0.0
    for p in nodes:
        max_penetration = max(max_penetration, r - float(np.linalg.norm(p - c)))
    for edge in edges_for(topology):
        a, b = edge_endpoints(nodes, anchors, edge)
        max_penetration = max(max_penetration, r - segment_distance_to_point(a, b, c))
    return max(0.0, float(max_penetration))


def perform_t1(nodes: Array, cfg: VertexConfig) -> Array:
    midpoint = 0.5 * (nodes[0] + nodes[1])
    old = nodes[1] - nodes[0]
    norm = float(np.linalg.norm(old))
    if norm < 1e-12:
        normal = np.asarray([0.0, 1.0])
    else:
        tangent = old / norm
        normal = np.asarray([-tangent[1], tangent[0]])
    return np.vstack(
        [
            midpoint + 0.5 * cfg.t1_seed_length * normal,
            midpoint - 0.5 * cfg.t1_seed_length * normal,
        ]
    )


def simulate(cfg: VertexConfig) -> tuple[list[State], list[dict[str, float | int | str]]]:
    strain_values = np.linspace(0.0, 1.0, cfg.frames)
    anchors0 = deformed_anchors(0.0, cfg)
    nodes = np.asarray([[-0.42, 0.0], [0.18, 0.0]], dtype=float)
    nodes, _, _ = relax(nodes, anchors0, "H", 0.0, cfg)

    topology = "H"
    t1_done = False
    cooldown = 0
    states: list[State] = []
    log: list[dict[str, float | int | str]] = []

    for frame, strain in enumerate(strain_values):
        anchors = deformed_anchors(float(strain), cfg)
        nodes, energy, residual = relax(nodes, anchors, topology, float(strain), cfg)

        length = central_length(nodes)
        plateau = plateau_residual(nodes, anchors, topology)
        penetration = obstacle_penetration(nodes, anchors, topology, cfg)
        event = ""
        pre_t1_length = np.nan

        if topology == "H" and not t1_done and length < cfg.t1_threshold and cooldown <= 0:
            event = "T1_switch_H_to_V"
            pre_t1_length = length
            nodes = perform_t1(nodes, cfg)
            topology = "V"
            t1_done = True
            cooldown = cfg.t1_cooldown
            nodes, energy, residual = relax(nodes, anchors, topology, float(strain), cfg)
            length = central_length(nodes)
            plateau = plateau_residual(nodes, anchors, topology)
            penetration = obstacle_penetration(nodes, anchors, topology, cfg)
        cooldown -= 1

        states.append(State(topology, nodes.copy(), anchors.copy(), frame, float(strain), t1_done))
        log.append(
            {
                "frame": frame,
                "strain": float(strain),
                "topology": topology,
                "central_length": length,
                "energy": energy,
                "force_balance_residual": residual,
                "plateau_residual": plateau,
                "obstacle_penetration": penetration,
                "pre_t1_length": pre_t1_length,
                "event": event,
            }
        )
    return states, log


def draw_state(ax: plt.Axes, state: State, cfg: VertexConfig) -> None:
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-1.45, 1.08)
    ax.set_ylim(-0.98, 0.98)
    ax.set_xticks([])
    ax.set_yticks([])

    ax.add_patch(
        Circle(
            cfg.obstacle_center,
            cfg.obstacle_radius,
            facecolor="0.78",
            edgecolor="0.35",
            lw=1.4,
            zorder=0,
        )
    )
    ax.add_patch(
        Circle(
            cfg.obstacle_center,
            cfg.obstacle_radius + cfg.film_clearance,
            facecolor="none",
            edgecolor="0.45",
            lw=1.0,
            ls="--",
            zorder=1,
        )
    )

    for edge in edges_for(state.topology):
        a, b = edge_endpoints(state.nodes, state.anchors, edge)
        is_central = edge[0] == "node"
        ax.plot(
            [a[0], b[0]],
            [a[1], b[1]],
            color="#0057b8" if is_central else "0.28",
            lw=3.0 if is_central else 2.0,
            solid_capstyle="round",
            zorder=2,
        )

    ax.scatter(state.anchors[:, 0], state.anchors[:, 1], s=36, c="0.15", marker="s", zorder=3)
    ax.scatter(state.nodes[:, 0], state.nodes[:, 1], s=62, c="#d62728", zorder=4)
    ax.text(
        -1.38,
        0.82,
        f"frame {state.frame}\nstrain {state.strain:.2f}\ntopology {state.topology}",
        fontsize=9,
        bbox={"boxstyle": "round,pad=0.25", "fc": "white", "ec": "0.85", "alpha": 0.86},
    )

    # Boundary loading arrows.
    ax.arrow(-1.32, 0.90, 0.30, 0.0, width=0.006, head_width=0.045, color="0.2")
    ax.arrow(-0.84, -0.90, -0.30, 0.0, width=0.006, head_width=0.045, color="0.2")


def save_keyframes(path: Path, states: list[State], log: list[dict[str, object]], cfg: VertexConfig) -> None:
    event_frames = [int(row["frame"]) for row in log if row["event"]]
    event_frame = event_frames[0] if event_frames else len(states) // 2
    picks = [0, max(0, event_frame - 4), event_frame, min(len(states) - 1, event_frame + 16)]
    titles = ["initial relaxed network", "edge collapse", "T1 reconnection", "post-T1 relaxation"]

    fig, axes = plt.subplots(1, 4, figsize=(13.2, 3.8), constrained_layout=True)
    for ax, idx, title in zip(axes, picks, titles):
        draw_state(ax, states[idx], cfg)
        ax.set_title(title, fontsize=10)
    fig.suptitle("Quasi-2D dry-foam vertex model: explicit T1 rearrangement near a micro-obstacle", fontsize=12)
    fig.savefig(path, dpi=220)
    plt.close(fig)


def save_diagnostics(path: Path, log: list[dict[str, object]]) -> None:
    frames = np.asarray([row["frame"] for row in log], dtype=float)
    length = np.asarray([row["central_length"] for row in log], dtype=float)
    energy = np.asarray([row["energy"] for row in log], dtype=float)
    plateau = np.asarray([row["plateau_residual"] for row in log], dtype=float)
    penetration = np.asarray([row["obstacle_penetration"] for row in log], dtype=float)
    force_res = np.asarray([row["force_balance_residual"] for row in log], dtype=float)
    event_frames = [row["frame"] for row in log if row["event"]]

    fig, axes = plt.subplots(2, 3, figsize=(13.0, 6.2), constrained_layout=True)
    axes[0, 0].plot(frames, length, color="#0057b8", lw=2)
    axes[0, 0].set_ylabel("central film length")
    axes[0, 0].set_xlabel("frame")

    axes[0, 1].plot(frames, energy, color="0.15", lw=2)
    axes[0, 1].set_ylabel("relaxed energy")
    axes[0, 1].set_xlabel("frame")

    axes[1, 0].plot(frames, plateau, color="#9b2226", lw=2)
    axes[1, 0].set_ylabel("Plateau residual |sum unit tangents|")
    axes[1, 0].set_xlabel("frame")

    axes[1, 1].plot(frames, penetration, color="#5f6f52", lw=2)
    axes[1, 1].set_ylabel("max obstacle penetration")
    axes[1, 1].set_xlabel("frame")

    axes[1, 2].semilogy(frames, np.maximum(force_res, 1e-16), color="#6c584c", lw=2)
    axes[1, 2].set_ylabel("force-balance residual")
    axes[1, 2].set_xlabel("frame")

    axes[0, 2].axis("off")
    summary = [
        "Quasi-static checks",
        f"max Plateau residual: {np.nanmax(plateau):.3e}",
        f"max force residual: {np.nanmax(force_res):.3e}",
        f"max obstacle penetration: {np.nanmax(penetration):.3e}",
        f"T1 frames: {event_frames if event_frames else 'none'}",
    ]
    axes[0, 2].text(0.0, 0.95, "\n".join(summary), va="top", fontsize=11)

    for ax in axes.flat:
        if not ax.has_data():
            continue
        for event_frame in event_frames:
            ax.axvline(event_frame, color="#d62728", ls="--", lw=1)
        ax.grid(alpha=0.22)
    fig.suptitle("Vertex-model diagnostics", fontsize=12)
    fig.savefig(path, dpi=220)
    plt.close(fig)


def save_animation(path: Path, states: list[State], cfg: VertexConfig) -> None:
    fig, ax = plt.subplots(figsize=(5.8, 4.5), constrained_layout=True)

    def update(i: int) -> Iterable[plt.Artist]:
        ax.clear()
        draw_state(ax, states[i], cfg)
        return ax.artists

    from matplotlib.animation import FuncAnimation

    ani = FuncAnimation(fig, update, frames=len(states), interval=60, blit=False)
    ani.save(path, writer=PillowWriter(fps=18))
    plt.close(fig)


def write_log(path: Path, log: list[dict[str, object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(log[0].keys()))
        writer.writeheader()
        writer.writerows(log)


def write_notes(path: Path, cfg: VertexConfig, log: list[dict[str, object]]) -> None:
    event_rows = [row for row in log if row["event"]]
    t1_text = "not triggered"
    if event_rows:
        row = event_rows[0]
        t1_text = f"frame {row['frame']} at strain {float(row['strain']):.4f}"

    notes = f"""# Quasi-2D Dry-Foam Vertex Model

This run models the local T1 mechanism in Fig. 2e with a dry-foam vertex model.
It is not a phase-field model: films are explicit edges and Plateau vertices are
explicit nodes.

## Governing Model

The relaxed network solves the equal-tension Plateau force-balance equations,
which are equivalent to minimizing the film-length energy when the obstacle
barrier is inactive:

```text
E = gamma * sum_e L_e + obstacle_barrier
```

with equal line tension on each film. At a relaxed three-fold Plateau junction,
force balance gives `u1 + u2 + u3 = 0`, i.e. 120-degree junctions. The diagnostic
`plateau_residual` reports the mean norm of this force-balance residual.

The circular micro-obstacle is imposed as an impenetrable barrier on vertices and
film segments:

```text
E_obs = k * ReLU(r_obs + clearance - distance(segment, obstacle_center))^2
```

## T1 Event

A T1 switch is triggered when the central film length falls below
`t1_threshold = {cfg.t1_threshold}`. The old H topology is replaced by a V
topology, seeded with a short new film normal to the collapsed one, then solved
again by Plateau force balance.

Detected T1: {t1_text}

The run is quasi-static. For each imposed boundary strain, the Plateau vertices
are solved by nonlinear least squares on the Plateau force-balance equations
before the next frame is advanced. The force-balance residual and Plateau
residual are exported in `vertex_t1_log.csv` and plotted in
`vertex_t1_diagnostics.png`.

## Why Film Thickness And Gravity Are Not In The Base Model

Film thickness is represented only through the event/clearance length scales
`t1_threshold` and `film_clearance`. This is appropriate for the local dry-foam
topological mechanism because the dominant event is geometric edge collapse, not
liquid drainage through a finite-thickness film.

Gravity is omitted in this local quasi-2D model. At 100-500 micrometre length
scales, the Bond number is typically small compared with surface-tension effects,
so gravity is not expected to control the millisecond-scale T1 rearrangement.
Gravity and drainage should be added only when modelling centimetre-scale wet
foam evolution or long-time liquid redistribution.
"""
    path.write_text(notes, encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", default=VertexConfig.outdir)
    parser.add_argument("--frames", type=int, default=VertexConfig.frames)
    args = parser.parse_args()

    cfg = VertexConfig(frames=args.frames, outdir=args.outdir)
    outdir = Path(cfg.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    states, log = simulate(cfg)
    write_log(outdir / "vertex_t1_log.csv", log)
    write_notes(outdir / "MODEL_NOTES.md", cfg, log)
    save_keyframes(outdir / "vertex_t1_keyframes.png", states, log, cfg)
    save_diagnostics(outdir / "vertex_t1_diagnostics.png", log)
    save_animation(outdir / "vertex_t1_animation.gif", states, cfg)

    events = [row for row in log if row["event"]]
    print(f"saved: {outdir / 'vertex_t1_keyframes.png'}")
    print(f"saved: {outdir / 'vertex_t1_diagnostics.png'}")
    print(f"saved: {outdir / 'vertex_t1_animation.gif'}")
    print(f"saved: {outdir / 'vertex_t1_log.csv'}")
    print(f"saved: {outdir / 'MODEL_NOTES.md'}")
    print(f"T1 events: {len(events)}")
    if events:
        print(events[0])


if __name__ == "__main__":
    main()
