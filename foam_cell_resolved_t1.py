"""
Cell-resolved two-dimensional dry-foam T1 model near a circular obstacle.

This script is intentionally different from a skeleton-only Plateau graph:
the four bubbles are explicit closed polygonal faces.  The central T1 is the
canonical local rearrangement:

    old topology: top and bottom bubbles share the short film
    new topology: left and right bubbles share the newly opened film

The continuous part is a vertex/film energy with area regularisation and a
solid-obstacle barrier.  The discrete part is the T1 edge flip when the active
film length reaches a small critical length.

It is a local 2D dry-foam model, not a full experimental reconstruction.
"""

from __future__ import annotations

import argparse
import csv
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.patches import Circle, Polygon
import numpy as np
from scipy.optimize import minimize


Array = np.ndarray
PointMap = Dict[str, Array]


FACE_ORDER = ("top", "right", "bottom", "left")
FACE_COLORS = {
    "top": "#8fd0ff",
    "right": "#ffbe7a",
    "bottom": "#a7df8e",
    "left": "#d7b7ff",
}


@dataclass
class Obstacle:
    center: Array
    radius: float
    clearance: float


@dataclass
class FoamState:
    frame: int
    time: float
    shear: float
    topology: str
    phase: str
    terminals: Array
    nodes: Array
    obstacle: Obstacle
    energy: float
    length_energy: float
    area_loss: float
    obstacle_loss: float
    central_length: float
    central_angle_deg: float
    max_area_error: float
    max_obstacle_penetration: float
    plateau_residual: float
    adjacency: str


def rotate90(v: Array) -> Array:
    return np.array([-v[1], v[0]], dtype=float)


def unit(v: Array, eps: float = 1.0e-12) -> Array:
    n = float(np.linalg.norm(v))
    if n < eps:
        return np.zeros_like(v, dtype=float)
    return v / n


def softplus(x: Array, beta: float = 35.0) -> Array:
    z = np.clip(beta * x, -60.0, 60.0)
    return np.log1p(np.exp(z)) / beta


def polygon_area(points: Array) -> float:
    x = points[:, 0]
    y = points[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def polygon_centroid(points: Array) -> Array:
    a = polygon_area(points)
    if abs(a) < 1.0e-10:
        return points.mean(axis=0)
    x = points[:, 0]
    y = points[:, 1]
    cross = x * np.roll(y, -1) - np.roll(x, -1) * y
    cx = float(np.sum((x + np.roll(x, -1)) * cross) / (6.0 * a))
    cy = float(np.sum((y + np.roll(y, -1)) * cross) / (6.0 * a))
    return np.array([cx, cy])


def base_terminals(arm: float = 1.22, central: float = 0.95) -> Array:
    """Terminals ordered as LT, LB, RT, RB before shear."""
    left = np.array([-0.5 * central, 0.0])
    right = np.array([0.5 * central, 0.0])
    return np.array(
        [
            left + arm * np.array([math.cos(2.0 * math.pi / 3.0), math.sin(2.0 * math.pi / 3.0)]),
            left + arm * np.array([math.cos(4.0 * math.pi / 3.0), math.sin(4.0 * math.pi / 3.0)]),
            right + arm * np.array([math.cos(math.pi / 3.0), math.sin(math.pi / 3.0)]),
            right + arm * np.array([math.cos(-math.pi / 3.0), math.sin(-math.pi / 3.0)]),
        ],
        dtype=float,
    )


def shear_terminals(terminals0: Array, shear: float) -> Array:
    matrix = np.array([[1.0, shear], [0.0, 1.0]], dtype=float)
    return terminals0 @ matrix.T


def obstacle_at(time: float) -> Obstacle:
    """A circular solid obstacle approaching from the right."""
    center = np.array([1.16 - 0.42 * time, 0.02 * math.sin(math.pi * time)], dtype=float)
    return Obstacle(center=center, radius=0.245, clearance=0.025)


def node_names(topology: str) -> Tuple[str, str]:
    return ("L", "R") if topology == "old" else ("U", "D")


def unpack_points(terminals: Array, nodes: Array, topology: str) -> PointMap:
    first, second = node_names(topology)
    return {
        "LT": terminals[0],
        "LB": terminals[1],
        "RT": terminals[2],
        "RB": terminals[3],
        first: nodes[0],
        second: nodes[1],
    }


def topology_edges(topology: str) -> List[Tuple[str, str]]:
    if topology == "old":
        return [("LT", "L"), ("LB", "L"), ("L", "R"), ("RT", "R"), ("RB", "R")]
    if topology == "new":
        return [("LT", "U"), ("RT", "U"), ("U", "D"), ("LB", "D"), ("RB", "D")]
    raise ValueError(f"unknown topology: {topology}")


def central_edge(topology: str) -> Tuple[str, str]:
    return ("L", "R") if topology == "old" else ("U", "D")


def face_polygons(terminals: Array, nodes: Array, topology: str) -> Dict[str, Array]:
    p = unpack_points(terminals, nodes, topology)
    if topology == "old":
        faces = {
            "top": np.array([p["LT"], p["RT"], p["R"], p["L"]]),
            "right": np.array([p["RT"], p["RB"], p["R"]]),
            "bottom": np.array([p["RB"], p["LB"], p["L"], p["R"]]),
            "left": np.array([p["LB"], p["LT"], p["L"]]),
        }
    elif topology == "new":
        faces = {
            "top": np.array([p["LT"], p["RT"], p["U"]]),
            "right": np.array([p["RT"], p["RB"], p["D"], p["U"]]),
            "bottom": np.array([p["RB"], p["LB"], p["D"]]),
            "left": np.array([p["LB"], p["LT"], p["U"], p["D"]]),
        }
    else:
        raise ValueError(f"unknown topology: {topology}")
    return faces


def face_areas(terminals: Array, nodes: Array, topology: str) -> Dict[str, float]:
    return {name: abs(polygon_area(poly)) for name, poly in face_polygons(terminals, nodes, topology).items()}


def film_length(points: PointMap, edges: Iterable[Tuple[str, str]]) -> float:
    return float(sum(np.linalg.norm(points[a] - points[b]) for a, b in edges))


def sample_segment(a: Array, b: Array, count: int = 15) -> Array:
    s = np.linspace(0.0, 1.0, count)
    return (1.0 - s[:, None]) * a + s[:, None] * b


def obstacle_penalties(points: PointMap, edges: Iterable[Tuple[str, str]], obstacle: Obstacle) -> Tuple[float, float]:
    samples = []
    for a, b in edges:
        samples.append(sample_segment(points[a], points[b], 17))
    cloud = np.vstack(samples)
    dist = np.linalg.norm(cloud - obstacle.center[None, :], axis=1)
    signed_violation = obstacle.radius + obstacle.clearance - dist
    smooth_violation = softplus(signed_violation)
    loss = float(np.mean(smooth_violation**2))
    max_penetration = float(np.max(np.maximum(0.0, obstacle.radius - dist)))
    return loss, max_penetration


def plateau_residual(points: PointMap, topology: str) -> float:
    residuals = []
    for node in node_names(topology):
        incident = []
        for a, b in topology_edges(topology):
            if a == node:
                incident.append(unit(points[b] - points[a]))
            elif b == node:
                incident.append(unit(points[a] - points[b]))
        residuals.append(float(np.linalg.norm(np.sum(incident, axis=0))))
    return float(max(residuals))


def components(
    x: Array,
    terminals: Array,
    topology: str,
    obstacle: Obstacle,
    area_targets: Dict[str, float],
    area_weight: float,
    obstacle_weight: float,
    previous_nodes: Array | None,
    viscous_weight: float,
) -> Tuple[float, float, float, float, float, float]:
    nodes = x.reshape(2, 2)
    points = unpack_points(terminals, nodes, topology)
    edges = topology_edges(topology)
    length_energy = film_length(points, edges)

    areas = face_areas(terminals, nodes, topology)
    area_loss = 0.0
    for name in FACE_ORDER:
        target = max(area_targets[name], 1.0e-8)
        area_loss += ((areas[name] - target) / target) ** 2
    area_loss *= area_weight

    obstacle_loss_raw, max_penetration = obstacle_penalties(points, edges, obstacle)
    obstacle_loss = obstacle_weight * obstacle_loss_raw

    viscous_loss = 0.0
    if previous_nodes is not None and viscous_weight > 0.0:
        diff = nodes - previous_nodes
        viscous_loss = 0.5 * viscous_weight * float(np.sum(diff * diff))

    total = length_energy + area_loss + obstacle_loss + viscous_loss
    return total, length_energy, area_loss, obstacle_loss, viscous_loss, max_penetration


def solve_nodes(
    terminals: Array,
    topology: str,
    obstacle: Obstacle,
    area_targets: Dict[str, float],
    init_nodes: Array,
    area_weight: float,
    obstacle_weight: float,
    previous_nodes: Array | None,
    viscous_weight: float,
) -> Tuple[Array, Dict[str, float]]:
    def objective(flat: Array) -> float:
        return components(
            flat,
            terminals,
            topology,
            obstacle,
            area_targets,
            area_weight,
            obstacle_weight,
            previous_nodes,
            viscous_weight,
        )[0]

    result = minimize(
        objective,
        init_nodes.reshape(-1),
        method="L-BFGS-B",
        options={"maxiter": 700, "ftol": 1.0e-12, "gtol": 1.0e-9, "maxls": 30},
    )
    nodes = result.x.reshape(2, 2)
    total, length_energy, area_loss, obstacle_loss, viscous_loss, max_penetration = components(
        result.x,
        terminals,
        topology,
        obstacle,
        area_targets,
        area_weight,
        obstacle_weight,
        previous_nodes,
        viscous_weight,
    )
    return nodes, {
        "energy": float(total),
        "length_energy": float(length_energy),
        "area_loss": float(area_loss),
        "obstacle_loss": float(obstacle_loss),
        "viscous_loss": float(viscous_loss),
        "max_obstacle_penetration": float(max_penetration),
        "success": float(result.success),
    }


def initial_old_nodes(terminals: Array) -> Array:
    left = 0.5 * (terminals[0] + terminals[1])
    right = 0.5 * (terminals[2] + terminals[3])
    return np.array([left + np.array([0.55, 0.0]), right + np.array([-0.55, 0.0])])


def adjacency_label(topology: str) -> str:
    if topology == "old":
        return "central film: top-bottom; left/right separated"
    return "central film: left-right; top/bottom separated"


def central_metrics(points: PointMap, topology: str) -> Tuple[float, float]:
    a, b = central_edge(topology)
    vec = points[b] - points[a]
    length = float(np.linalg.norm(vec))
    angle = math.degrees(math.atan2(vec[1], vec[0]))
    return length, angle


def make_state(
    frame: int,
    time: float,
    shear: float,
    topology: str,
    phase: str,
    terminals: Array,
    nodes: Array,
    obstacle: Obstacle,
    metrics: Dict[str, float],
    area_targets: Dict[str, float],
) -> FoamState:
    points = unpack_points(terminals, nodes, topology)
    central_length, central_angle_deg = central_metrics(points, topology)
    areas = face_areas(terminals, nodes, topology)
    max_area_error = max(abs(areas[name] - area_targets[name]) / max(area_targets[name], 1.0e-8) for name in FACE_ORDER)
    return FoamState(
        frame=frame,
        time=float(time),
        shear=float(shear),
        topology=topology,
        phase=phase,
        terminals=terminals.copy(),
        nodes=nodes.copy(),
        obstacle=Obstacle(obstacle.center.copy(), obstacle.radius, obstacle.clearance),
        energy=metrics["energy"],
        length_energy=metrics["length_energy"],
        area_loss=metrics["area_loss"],
        obstacle_loss=metrics["obstacle_loss"],
        central_length=central_length,
        central_angle_deg=central_angle_deg,
        max_area_error=max_area_error,
        max_obstacle_penetration=metrics["max_obstacle_penetration"],
        plateau_residual=plateau_residual(points, topology),
        adjacency=adjacency_label(topology),
    )


def simulate(
    frames: int,
    max_shear: float,
    critical_length: float,
    nucleation_length: float,
    area_weight: float,
    obstacle_weight: float,
    viscous_weight: float,
) -> Tuple[List[FoamState], Dict[str, float]]:
    terminals0 = base_terminals()
    t0 = shear_terminals(terminals0, 0.0)
    old0 = initial_old_nodes(t0)
    area_targets = face_areas(t0, old0, "old")

    states: List[FoamState] = []
    topology = "old"
    old_prev: Array | None = None
    new_prev: Array | None = None
    event_frame = -1
    event_time = math.nan
    old_direction_at_event = np.array([1.0, 0.0])

    for frame in range(frames):
        time = frame / (frames - 1)
        shear = max_shear * time
        terminals = shear_terminals(terminals0, shear)
        obstacle = obstacle_at(time)

        if topology == "old":
            init = old_prev if old_prev is not None else initial_old_nodes(terminals)
            previous = old_prev if old_prev is not None else None
            nodes, metrics = solve_nodes(
                terminals,
                "old",
                obstacle,
                area_targets,
                init,
                area_weight,
                obstacle_weight,
                previous,
                viscous_weight,
            )
            points = unpack_points(terminals, nodes, "old")
            length, _ = central_metrics(points, "old")
            phase = "pre-T1 relaxation"
            if length <= critical_length and frame > 4:
                phase = "edge collapse"
                event_frame = frame
                event_time = time
                old_vec = points["R"] - points["L"]
                if np.linalg.norm(old_vec) > 1.0e-9:
                    old_direction_at_event = unit(old_vec)
                midpoint = 0.5 * (points["L"] + points["R"])
                normal = unit(rotate90(old_direction_at_event))
                if np.linalg.norm(normal) < 1.0e-9:
                    normal = np.array([0.0, 1.0])
                new_prev = np.array(
                    [
                        midpoint + 0.5 * nucleation_length * normal,
                        midpoint - 0.5 * nucleation_length * normal,
                    ]
                )
                topology = "new"

            states.append(
                make_state(frame, time, shear, "old", phase, terminals, nodes, obstacle, metrics, area_targets)
            )
            old_prev = nodes
        else:
            init = new_prev if new_prev is not None else np.array([terminals.mean(axis=0) + [0.0, 0.05], terminals.mean(axis=0) - [0.0, 0.05]])
            previous = new_prev
            nodes, metrics = solve_nodes(
                terminals,
                "new",
                obstacle,
                area_targets,
                init,
                area_weight,
                obstacle_weight,
                previous,
                viscous_weight,
            )
            phase = "post-T1 relaxation"
            if event_frame >= 0 and frame - event_frame <= 8:
                phase = "new film opening"
            states.append(
                make_state(frame, time, shear, "new", phase, terminals, nodes, obstacle, metrics, area_targets)
            )
            new_prev = nodes

    metadata = {
        "event_frame": float(event_frame),
        "event_time": float(event_time),
        "target_area_top": area_targets["top"],
        "target_area_right": area_targets["right"],
        "target_area_bottom": area_targets["bottom"],
        "target_area_left": area_targets["left"],
    }
    return states, metadata


def outer_boundary(terminals: Array) -> Array:
    return np.array([terminals[0], terminals[2], terminals[3], terminals[1]])


def draw_state(ax: plt.Axes, state: FoamState, title: str | None = None) -> None:
    ax.set_aspect("equal")
    ax.axis("off")

    boundary = outer_boundary(state.terminals)
    ax.plot(*np.r_[boundary, boundary[:1]].T, color="#222222", lw=1.4, zorder=1)

    faces = face_polygons(state.terminals, state.nodes, state.topology)
    for name in FACE_ORDER:
        poly = faces[name]
        patch = Polygon(poly, closed=True, facecolor=FACE_COLORS[name], edgecolor="#4a4a4a", lw=1.2, alpha=0.58, zorder=2)
        ax.add_patch(patch)
        c = polygon_centroid(poly)
        ax.text(c[0], c[1], name, ha="center", va="center", fontsize=10, color="#111111", weight="bold", zorder=5)

    points = unpack_points(state.terminals, state.nodes, state.topology)
    for a, b in topology_edges(state.topology):
        pa = points[a]
        pb = points[b]
        is_central = tuple(sorted((a, b))) == tuple(sorted(central_edge(state.topology)))
        ax.plot(
            [pa[0], pb[0]],
            [pa[1], pb[1]],
            color="#0057b8" if is_central else "#2e2e2e",
            lw=4.2 if is_central else 2.3,
            solid_capstyle="round",
            zorder=4,
        )

    terminal_xy = state.terminals
    ax.scatter(terminal_xy[:, 0], terminal_xy[:, 1], marker="s", s=34, color="#111111", zorder=6)
    ax.scatter(state.nodes[:, 0], state.nodes[:, 1], s=50, color="#e21d2f", zorder=7)

    obs = Circle(state.obstacle.center, state.obstacle.radius, facecolor="#bdbdbd", edgecolor="#565656", lw=1.6, alpha=0.90, zorder=8)
    clearance = Circle(
        state.obstacle.center,
        state.obstacle.radius + state.obstacle.clearance,
        facecolor="none",
        edgecolor="#777777",
        lw=1.1,
        ls="--",
        zorder=8,
    )
    ax.add_patch(obs)
    ax.add_patch(clearance)
    ax.text(
        state.obstacle.center[0],
        state.obstacle.center[1] - state.obstacle.radius - 0.12,
        "micro-obstacle",
        ha="center",
        va="top",
        fontsize=8,
        color="#333333",
        zorder=9,
    )

    label = f"t {state.time:.2f} | gamma {state.shear:.2f}\n{state.phase}\nL* {state.central_length:.3f}"
    ax.text(
        0.02,
        0.98,
        label,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=9,
        bbox={"boxstyle": "round,pad=0.3", "fc": "white", "ec": "#d8d8d8", "alpha": 0.9},
        zorder=10,
    )
    if title:
        ax.set_title(title, fontsize=13, pad=8)

    all_xy = np.vstack([state.terminals, state.nodes, state.obstacle.center[None, :]])
    min_xy = all_xy.min(axis=0) - np.array([0.45, 0.45])
    max_xy = all_xy.max(axis=0) + np.array([0.45, 0.45])
    ax.set_xlim(min_xy[0], max_xy[0])
    ax.set_ylim(min_xy[1], max_xy[1])


def save_keyframes(states: List[FoamState], metadata: Dict[str, float], path: Path) -> None:
    event = int(metadata["event_frame"])
    if event < 0:
        picks = [0, len(states) // 3, 2 * len(states) // 3, len(states) - 1]
    else:
        picks = [0, max(0, event - 2), min(len(states) - 1, event + 6), min(len(states) - 1, event + 18)]
    titles = ["initial cells", "edge collapse", "topology switch", "post-event cells"]
    fig, axes = plt.subplots(1, 4, figsize=(18, 4.8), constrained_layout=True)
    fig.suptitle("Cell-resolved local T1: bubble faces, obstacle barrier, and adjacency flip", fontsize=16)
    for ax, idx, title in zip(axes, picks, titles):
        draw_state(ax, states[idx], title)
    fig.savefig(path, dpi=220)
    plt.close(fig)


def save_animation(states: List[FoamState], path: Path) -> None:
    fig, ax = plt.subplots(figsize=(6.5, 5.4))

    def update(i: int):
        ax.clear()
        draw_state(ax, states[i])
        return []

    ani = FuncAnimation(fig, update, frames=len(states), interval=70, blit=False)
    ani.save(path, writer=PillowWriter(fps=14), dpi=140)
    plt.close(fig)


def save_diagnostics(states: List[FoamState], metadata: Dict[str, float], path: Path) -> None:
    time = np.array([s.time for s in states])
    central = np.array([s.central_length for s in states])
    energy = np.array([s.length_energy for s in states])
    area = np.array([s.max_area_error for s in states])
    penetration = np.array([s.max_obstacle_penetration for s in states])
    plateau = np.array([s.plateau_residual for s in states])
    event_time = metadata["event_time"]

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.8), constrained_layout=True)
    axes = axes.ravel()
    axes[0].plot(time, central, color="#0057b8", lw=2.2)
    axes[0].set_ylabel("active central film length")
    axes[0].set_xlabel("normalised time")
    axes[0].set_title("T1 trigger length")

    axes[1].plot(time, energy, color="#222222", lw=2.0)
    axes[1].set_ylabel("film-length energy")
    axes[1].set_xlabel("normalised time")
    axes[1].set_title("surface-energy branch")

    axes[2].plot(time, area, label="max area error", color="#b45f06", lw=2.0)
    axes[2].plot(time, penetration, label="max obstacle penetration", color="#9b1c31", lw=2.0)
    axes[2].set_ylabel("dimensionless / length")
    axes[2].set_xlabel("normalised time")
    axes[2].legend(frameon=False)
    axes[2].set_title("face and obstacle constraints")

    axes[3].plot(time, plateau, color="#24693d", lw=2.0)
    axes[3].set_ylabel("|sum unit film tensions|")
    axes[3].set_xlabel("normalised time")
    axes[3].set_title("Plateau residual at internal vertices")

    if not math.isnan(event_time):
        for ax in axes:
            ax.axvline(event_time, color="#e21d2f", lw=1.4, ls="--")
            ax.grid(alpha=0.25)

    fig.savefig(path, dpi=220)
    plt.close(fig)


def save_csv(states: List[FoamState], path: Path) -> None:
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(
            [
                "frame",
                "time",
                "shear",
                "topology",
                "phase",
                "central_length",
                "central_angle_deg",
                "film_length_energy",
                "area_loss",
                "obstacle_loss",
                "max_area_error",
                "max_obstacle_penetration",
                "plateau_residual",
                "adjacency",
            ]
        )
        for s in states:
            writer.writerow(
                [
                    s.frame,
                    f"{s.time:.8f}",
                    f"{s.shear:.8f}",
                    s.topology,
                    s.phase,
                    f"{s.central_length:.10f}",
                    f"{s.central_angle_deg:.8f}",
                    f"{s.length_energy:.10f}",
                    f"{s.area_loss:.10e}",
                    f"{s.obstacle_loss:.10e}",
                    f"{s.max_area_error:.10e}",
                    f"{s.max_obstacle_penetration:.10e}",
                    f"{s.plateau_residual:.10e}",
                    s.adjacency,
                ]
            )


def save_notes(path: Path, states: List[FoamState], metadata: Dict[str, float], args: argparse.Namespace) -> None:
    event_frame = int(metadata["event_frame"])
    event_state = states[event_frame] if event_frame >= 0 else None
    final = states[-1]
    text = [
        "# Cell-resolved local T1 foam model",
        "",
        "This output fixes the skeleton-only problem: bubbles are represented as closed polygonal faces.",
        "",
        "Model state:",
        "",
        "- Vertices: two internal Plateau vertices plus four boundary terminals.",
        "- Faces: four explicit bubbles named top, right, bottom, and left.",
        "- Films: straight dry-foam edges with surface energy proportional to total film length.",
        "- Obstacle: a circular excluded disk; sampled film points are penalised if they enter the disk plus clearance.",
        "- T1 rule: when the old central film length falls below the critical length, the half-edge connectivity flips.",
        "- Post-event seed: the new film is initialised as a microscopic edge in the conjugate direction, then relaxed by the same energy. It is not imposed as a final perpendicular constraint.",
        "",
        "Important limitation:",
        "",
        "This is a controlled local 2D vertex/cell model for the active T1 neighbourhood. It is not yet a paper-grade predictive simulation of the full experimental foam image. A paper-grade version would need segmented experimental cell geometry, calibrated film tension/viscosity/area constraints, and validation against measured T1 time and vertex trajectories.",
        "",
        "Run parameters:",
        "",
        f"- frames: {args.frames}",
        f"- max_shear: {args.max_shear}",
        f"- critical_length: {args.critical_length}",
        f"- nucleation_length: {args.nucleation_length}",
        f"- area_weight: {args.area_weight}",
        f"- obstacle_weight: {args.obstacle_weight}",
        f"- viscous_weight: {args.viscous_weight}",
        "",
        "Event summary:",
        "",
        f"- event_frame: {event_frame}",
        f"- event_time: {metadata['event_time']:.6f}",
        f"- final_topology: {final.topology}",
        f"- final_central_length: {final.central_length:.6f}",
        f"- final_max_area_error: {final.max_area_error:.6e}",
        f"- final_max_obstacle_penetration: {final.max_obstacle_penetration:.6e}",
        f"- final_plateau_residual: {final.plateau_residual:.6e}",
    ]
    if event_state is not None:
        text.extend(
            [
                f"- event_shear: {event_state.shear:.6f}",
                f"- event_central_length: {event_state.central_length:.6f}",
                f"- pre_event_adjacency: top-bottom shared central film",
                f"- post_event_adjacency: left-right shared central film",
            ]
        )
    path.write_text("\n".join(text) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Cell-resolved local dry-foam T1 model with explicit bubble faces.")
    parser.add_argument("--outdir", default="outputs/foam_cell_resolved_t1", help="output directory")
    parser.add_argument("--frames", type=int, default=124, help="number of animation frames")
    parser.add_argument("--max-shear", type=float, default=1.45, help="maximum simple shear strain")
    parser.add_argument("--critical-length", type=float, default=0.085, help="T1 collapse threshold for old central edge")
    parser.add_argument("--nucleation-length", type=float, default=0.035, help="initial microscopic length for new edge")
    parser.add_argument("--area-weight", type=float, default=0.0, help="soft bubble-area conservation weight")
    parser.add_argument("--obstacle-weight", type=float, default=800.0, help="solid obstacle barrier weight")
    parser.add_argument("--viscous-weight", type=float, default=1.5, help="implicit overdamped relaxation weight")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    states, metadata = simulate(
        frames=args.frames,
        max_shear=args.max_shear,
        critical_length=args.critical_length,
        nucleation_length=args.nucleation_length,
        area_weight=args.area_weight,
        obstacle_weight=args.obstacle_weight,
        viscous_weight=args.viscous_weight,
    )

    save_keyframes(states, metadata, outdir / "cell_t1_keyframes.png")
    save_animation(states, outdir / "cell_t1_animation.gif")
    save_diagnostics(states, metadata, outdir / "cell_t1_diagnostics.png")
    save_csv(states, outdir / "cell_t1_log.csv")
    save_notes(outdir / "MODEL_NOTES.md", states, metadata, args)

    event_frame = int(metadata["event_frame"])
    print(f"saved: {outdir}")
    print(f"frames: {len(states)}")
    print(f"T1 event frame: {event_frame}")
    if event_frame >= 0:
        event = states[event_frame]
        print(f"T1 event time: {event.time:.4f}, shear: {event.shear:.4f}, old edge length: {event.central_length:.5f}")
    print(f"final topology: {states[-1].topology}")
    print(f"final central length: {states[-1].central_length:.5f}")
    print(f"final max area error: {states[-1].max_area_error:.3e}")
    print(f"final max obstacle penetration: {states[-1].max_obstacle_penetration:.3e}")
    print(f"final plateau residual: {states[-1].plateau_residual:.3e}")


if __name__ == "__main__":
    main()
