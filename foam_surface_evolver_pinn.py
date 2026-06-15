"""
Surface-Evolver-style PINN for a local 2D foam T1 event.

This is not a wrapper around Surface Evolver.  It encodes the same kind of
2D string-model physics used by Evolver directly into a self-supervised
PyTorch loss:

    film energy        gamma * sum(edge lengths)
    body constraints   fixed bubble areas with learned pressures
    solid obstacle     differentiable exclusion barrier
    external loading   weakly clamped outer vertices under simple shear
    T1 event           old and new cellular complexes joined at a learned tau

The neural network predicts vertex coordinates and bubble pressures as
functions of normalized loading time.  There are no trajectory labels.
"""

from __future__ import annotations

import argparse
import csv
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.patches import Circle, Polygon
import numpy as np
import torch
import torch.nn as nn


Tensor = torch.Tensor


BOUNDARY = [f"P{i}" for i in range(8)]
FACES = ["top", "right", "bottom", "left"]
COLORS = {
    "top": "#8fd0ff",
    "right": "#ffbe7a",
    "bottom": "#a7df8e",
    "left": "#d7b7ff",
}


@dataclass(frozen=True)
class Topology:
    name: str
    vertices: Tuple[str, ...]
    edges: Tuple[Tuple[str, str], ...]
    faces: Dict[str, Tuple[str, ...]]
    central: Tuple[str, str]


OLD = Topology(
    name="old",
    vertices=tuple(BOUNDARY + ["C1", "C2"]),
    edges=(
        ("P0", "P1"),
        ("P1", "P2"),
        ("P2", "P3"),
        ("P3", "P4"),
        ("P4", "P5"),
        ("P5", "P6"),
        ("P6", "P7"),
        ("P7", "P0"),
        ("P0", "C1"),
        ("P6", "C1"),
        ("C1", "C2"),
        ("P2", "C2"),
        ("P4", "C2"),
    ),
    faces={
        "top": ("P0", "P1", "P2", "C2", "C1"),
        "right": ("P2", "P3", "P4", "C2"),
        "bottom": ("P4", "P5", "P6", "C1", "C2"),
        "left": ("P6", "P7", "P0", "C1"),
    },
    central=("C1", "C2"),
)


NEW = Topology(
    name="new",
    vertices=tuple(BOUNDARY + ["U", "D"]),
    edges=(
        ("P0", "P1"),
        ("P1", "P2"),
        ("P2", "P3"),
        ("P3", "P4"),
        ("P4", "P5"),
        ("P5", "P6"),
        ("P6", "P7"),
        ("P7", "P0"),
        ("P0", "U"),
        ("P2", "U"),
        ("U", "D"),
        ("P6", "D"),
        ("P4", "D"),
    ),
    faces={
        "top": ("P0", "P1", "P2", "U"),
        "right": ("P2", "P3", "P4", "D", "U"),
        "bottom": ("P4", "P5", "P6", "D"),
        "left": ("P6", "P7", "P0", "U", "D"),
    },
    central=("U", "D"),
)


def vertex_index(topology: Topology) -> Dict[str, int]:
    return {name: i for i, name in enumerate(topology.vertices)}


def base_boundary_np() -> np.ndarray:
    return np.array(
        [
            [-1.25, 1.00],
            [0.00, 1.08],
            [1.25, 1.00],
            [1.38, 0.00],
            [1.25, -1.00],
            [0.00, -1.08],
            [-1.25, -1.00],
            [-1.38, 0.00],
        ],
        dtype=np.float32,
    )


def shear_matrix(t: Tensor, max_shear: float) -> Tensor:
    gamma = max_shear * t[..., 0]
    batch = t.shape[0]
    mat = torch.zeros(batch, 2, 2, device=t.device, dtype=t.dtype)
    mat[:, 0, 0] = 1.0
    mat[:, 0, 1] = gamma
    mat[:, 1, 1] = 1.0
    return mat


def affine_points(points: Tensor, t: Tensor, max_shear: float) -> Tensor:
    mat = shear_matrix(t, max_shear)
    return torch.einsum("bij,vj->bvi", mat, points)


def reference_coords(topology: Topology, t: Tensor, max_shear: float) -> Tensor:
    device = t.device
    dtype = t.dtype
    boundary = torch.tensor(base_boundary_np(), device=device, dtype=dtype)
    boundary = affine_points(boundary, t, max_shear)
    coords = []
    for name in topology.vertices:
        if name in BOUNDARY:
            coords.append(boundary[:, BOUNDARY.index(name), :])
        elif topology.name == "old":
            # A smooth reference only for conditioning the network; physics is
            # imposed by the loss, not by supervised trajectory labels.
            shrink = torch.clamp(1.0 - 1.12 * t[:, 0], min=0.06)
            c1 = torch.stack((-0.46 * shrink, -0.10 * t[:, 0]), dim=1)
            c2 = torch.stack((0.46 * shrink, 0.10 * t[:, 0]), dim=1)
            internal = {"C1": c1, "C2": c2}[name]
            internal = torch.einsum("bij,bj->bi", shear_matrix(t, max_shear), internal)
            coords.append(internal)
        else:
            opening = torch.clamp((t[:, 0] - 0.60) / 0.40, min=0.04, max=1.0)
            u = torch.stack((-0.05 + 0.08 * t[:, 0], 0.04 + 0.52 * opening), dim=1)
            d = torch.stack((0.05 - 0.08 * t[:, 0], -0.04 - 0.52 * opening), dim=1)
            internal = {"U": u, "D": d}[name]
            internal = torch.einsum("bij,bj->bi", shear_matrix(t, max_shear), internal)
            coords.append(internal)
    return torch.stack(coords, dim=1)


def polygon_area(coords: Tensor, indices: Sequence[int]) -> Tensor:
    poly = coords[:, indices, :]
    x = poly[:, :, 0]
    y = poly[:, :, 1]
    return 0.5 * torch.sum(x * torch.roll(y, shifts=-1, dims=1) - y * torch.roll(x, shifts=-1, dims=1), dim=1)


def positive_area(coords: Tensor, topology: Topology) -> Tensor:
    index = vertex_index(topology)
    areas = []
    for face in FACES:
        signed = polygon_area(coords, [index[name] for name in topology.faces[face]])
        areas.append(torch.sqrt(signed * signed + 1.0e-10))
    return torch.stack(areas, dim=1)


def edge_lengths(coords: Tensor, topology: Topology) -> Tensor:
    index = vertex_index(topology)
    lengths = []
    for a, b in topology.edges:
        delta = coords[:, index[a], :] - coords[:, index[b], :]
        lengths.append(torch.sqrt(torch.sum(delta * delta, dim=1) + 1.0e-10))
    return torch.stack(lengths, dim=1)


def central_length(coords: Tensor, topology: Topology) -> Tensor:
    index = vertex_index(topology)
    a, b = topology.central
    delta = coords[:, index[a], :] - coords[:, index[b], :]
    return torch.sqrt(torch.sum(delta * delta, dim=1) + 1.0e-10)


def central_midpoint(coords: Tensor, topology: Topology) -> Tensor:
    index = vertex_index(topology)
    a, b = topology.central
    return 0.5 * (coords[:, index[a], :] + coords[:, index[b], :])


def obstacle_center(t: Tensor, max_shear: float) -> Tensor:
    # The solid is not a data-derived outline.  It is a prescribed boundary
    # condition representing the micro-obstacle moving into the local foam.
    x = 1.78 - 0.74 * t[:, 0]
    y = 0.03 * torch.sin(math.pi * t[:, 0])
    return torch.stack((x, y), dim=1)


def softplus(x: Tensor, beta: float = 36.0) -> Tensor:
    return torch.nn.functional.softplus(beta * x) / beta


def obstacle_violation(coords: Tensor, topology: Topology, t: Tensor, radius: float, clearance: float) -> Tensor:
    index = vertex_index(topology)
    center = obstacle_center(t, max_shear=0.0)
    # Sample each film at several points; this is the differentiable analogue
    # of an excluded solid boundary constraint.
    samples = []
    s = torch.linspace(0.0, 1.0, 13, device=coords.device, dtype=coords.dtype)
    for a, b in topology.edges:
        pa = coords[:, index[a], :]
        pb = coords[:, index[b], :]
        seg = (1.0 - s[None, :, None]) * pa[:, None, :] + s[None, :, None] * pb[:, None, :]
        samples.append(seg)
    cloud = torch.cat(samples, dim=1)
    dist = torch.sqrt(torch.sum((cloud - center[:, None, :]) ** 2, dim=2) + 1.0e-10)
    signed = radius + clearance - dist
    smooth = softplus(signed)
    hard_penetration = torch.clamp(radius - dist, min=0.0)
    return smooth, hard_penetration


class PhaseNet(nn.Module):
    def __init__(self, topology: Topology, hidden: int = 96, layers: int = 4):
        super().__init__()
        self.topology = topology
        inp = 5
        out = len(topology.vertices) * 2 + len(FACES)
        blocks: List[nn.Module] = [nn.Linear(inp, hidden), nn.SiLU()]
        for _ in range(layers - 1):
            blocks.extend([nn.Linear(hidden, hidden), nn.SiLU()])
        blocks.append(nn.Linear(hidden, out))
        self.net = nn.Sequential(*blocks)
        for module in self.net:
            if isinstance(module, nn.Linear):
                nn.init.xavier_uniform_(module.weight, gain=0.8)
                nn.init.zeros_(module.bias)

    def forward(self, t: Tensor, max_shear: float) -> Tuple[Tensor, Tensor]:
        feat = torch.cat(
            [
                t,
                torch.sin(math.pi * t),
                torch.cos(math.pi * t),
                torch.sin(2.0 * math.pi * t),
                torch.cos(2.0 * math.pi * t),
            ],
            dim=1,
        )
        raw = self.net(feat)
        n = len(self.topology.vertices)
        delta = 0.34 * torch.tanh(raw[:, : 2 * n].reshape(-1, n, 2))
        pressure = 2.5 * torch.tanh(raw[:, 2 * n : 2 * n + len(FACES)])
        coords = reference_coords(self.topology, t, max_shear) + delta
        return coords, pressure


class T1PINN(nn.Module):
    def __init__(self, hidden: int = 96, layers: int = 4):
        super().__init__()
        self.old_net = PhaseNet(OLD, hidden=hidden, layers=layers)
        self.new_net = PhaseNet(NEW, hidden=hidden, layers=layers)
        # tau is bounded to a physically plausible interior interval.
        self.tau_raw = nn.Parameter(torch.tensor(0.8))

    def tau(self) -> Tensor:
        return 0.45 + 0.40 * torch.sigmoid(self.tau_raw)


def target_areas(device: torch.device, dtype: torch.dtype, max_shear: float) -> Tensor:
    t0 = torch.zeros(1, 1, device=device, dtype=dtype)
    coords = reference_coords(OLD, t0, max_shear)
    return positive_area(coords, OLD).detach()[0]


def augmented_energy(
    coords: Tensor,
    pressure: Tensor,
    topology: Topology,
    t: Tensor,
    targets: Tensor,
    max_shear: float,
    radius: float,
    clearance: float,
    boundary_weight: float,
    obstacle_weight: float,
) -> Dict[str, Tensor]:
    lengths = edge_lengths(coords, topology)
    line_energy = lengths.sum(dim=1)
    areas = positive_area(coords, topology)
    area_error = areas - targets[None, :]
    pressure_work = torch.sum(pressure * area_error, dim=1)

    boundary_target = affine_points(torch.tensor(base_boundary_np(), device=coords.device, dtype=coords.dtype), t, max_shear)
    boundary_coords = coords[:, : len(BOUNDARY), :]
    boundary_loss = torch.mean((boundary_coords - boundary_target) ** 2, dim=(1, 2))

    smooth_violation, hard_penetration = obstacle_violation(coords, topology, t, radius, clearance)
    obstacle_loss = torch.mean(smooth_violation * smooth_violation, dim=1)

    energy = line_energy + pressure_work + boundary_weight * boundary_loss + obstacle_weight * obstacle_loss
    return {
        "energy": energy,
        "line_energy": line_energy,
        "areas": areas,
        "area_error": area_error,
        "boundary_loss": boundary_loss,
        "obstacle_loss": obstacle_loss,
        "hard_penetration": hard_penetration.max(dim=1).values,
    }


def equilibrium_loss(
    model: T1PINN,
    topology: Topology,
    t: Tensor,
    targets: Tensor,
    args: argparse.Namespace,
) -> Dict[str, Tensor]:
    net = model.old_net if topology.name == "old" else model.new_net
    coords, pressure = net(t, args.max_shear)
    coords.retain_grad()
    terms = augmented_energy(
        coords,
        pressure,
        topology,
        t,
        targets,
        args.max_shear,
        args.obstacle_radius,
        args.clearance,
        args.boundary_weight,
        args.obstacle_weight,
    )
    grad = torch.autograd.grad(terms["energy"].sum(), coords, create_graph=True, retain_graph=True)[0]
    force_residual = torch.mean(grad * grad)
    area_residual = torch.mean((terms["area_error"] / targets[None, :]) ** 2)
    boundary_residual = torch.mean(terms["boundary_loss"])
    obstacle_residual = torch.mean(terms["obstacle_loss"])
    pressure_reg = torch.mean(pressure * pressure)
    central = central_length(coords, topology)
    return {
        "coords": coords,
        "pressure": pressure,
        "force": force_residual,
        "area": area_residual,
        "boundary": boundary_residual,
        "obstacle": obstacle_residual,
        "pressure": pressure_reg,
        "central": central,
        "line": torch.mean(terms["line_energy"]),
        "penetration": torch.mean(terms["hard_penetration"]),
    }


def loss_batch(model: T1PINN, targets: Tensor, args: argparse.Namespace, device: torch.device) -> Dict[str, Tensor]:
    n = args.collocation
    s = torch.linspace(0.0, 1.0, n, device=device).reshape(-1, 1)
    jitter = (torch.rand_like(s) - 0.5) / max(n, 1)
    s = torch.clamp(s + jitter, 0.0, 1.0)
    tau = model.tau()
    t_old = tau * s
    t_new = tau + (1.0 - tau) * s

    old = equilibrium_loss(model, OLD, t_old, targets, args)
    new = equilibrium_loss(model, NEW, t_new, targets, args)

    tau_t = tau.reshape(1, 1)
    old_tau_coords, _ = model.old_net(tau_t, args.max_shear)
    new_tau_coords, _ = model.new_net(tau_t, args.max_shear)
    old_l = central_length(old_tau_coords, OLD)
    new_l = central_length(new_tau_coords, NEW)
    old_mid = central_midpoint(old_tau_coords, OLD)
    new_mid = central_midpoint(new_tau_coords, NEW)

    old_terms = augmented_energy(
        old_tau_coords,
        torch.zeros(1, len(FACES), device=device),
        OLD,
        tau_t,
        targets,
        args.max_shear,
        args.obstacle_radius,
        args.clearance,
        args.boundary_weight,
        args.obstacle_weight,
    )
    new_terms = augmented_energy(
        new_tau_coords,
        torch.zeros(1, len(FACES), device=device),
        NEW,
        tau_t,
        targets,
        args.max_shear,
        args.obstacle_radius,
        args.clearance,
        args.boundary_weight,
        args.obstacle_weight,
    )

    event_loss = (
        ((old_l - args.critical_length) / args.critical_length) ** 2
        + ((new_l - args.nucleation_length) / args.nucleation_length) ** 2
        + torch.mean((old_mid - new_mid) ** 2) / (args.critical_length**2)
        + torch.relu(new_terms["line_energy"] - old_terms["line_energy"] + args.energy_margin) ** 2
    ).mean()

    t0 = torch.zeros(1, 1, device=device)
    init_coords, _ = model.old_net(t0, args.max_shear)
    init_ref = reference_coords(OLD, t0, args.max_shear)
    init_loss = torch.mean((init_coords - init_ref) ** 2)

    total = (
        args.force_loss_weight * (old["force"] + new["force"])
        + args.area_loss_weight * (old["area"] + new["area"])
        + args.boundary_loss_weight * (old["boundary"] + new["boundary"])
        + args.obstacle_loss_weight * (old["obstacle"] + new["obstacle"])
        + args.pressure_loss_weight * (old["pressure"] + new["pressure"])
        + args.event_loss_weight * event_loss
        + args.init_loss_weight * init_loss
    )
    return {
        "loss": total,
        "old_force": old["force"],
        "new_force": new["force"],
        "area": old["area"] + new["area"],
        "boundary": old["boundary"] + new["boundary"],
        "obstacle": old["obstacle"] + new["obstacle"],
        "pressure": old["pressure"] + new["pressure"],
        "event": event_loss,
        "init": init_loss,
        "tau": tau.detach(),
        "old_l_tau": old_l.detach()[0],
        "new_l_tau": new_l.detach()[0],
    }


@torch.no_grad()
def eval_state(model: T1PINN, t_value: float, args: argparse.Namespace, device: torch.device) -> Dict[str, np.ndarray | float | str]:
    tau = float(model.tau().cpu())
    topology = OLD if t_value <= tau else NEW
    net = model.old_net if topology.name == "old" else model.new_net
    t = torch.tensor([[t_value]], device=device, dtype=torch.float32)
    coords, pressure = net(t, args.max_shear)
    targets = target_areas(device, torch.float32, args.max_shear)
    terms = augmented_energy(
        coords,
        pressure,
        topology,
        t,
        targets,
        args.max_shear,
        args.obstacle_radius,
        args.clearance,
        args.boundary_weight,
        args.obstacle_weight,
    )
    return {
        "time": t_value,
        "tau": tau,
        "topology": topology.name,
        "coords": coords[0].cpu().numpy(),
        "pressure": pressure[0].cpu().numpy(),
        "central_length": float(central_length(coords, topology)[0].cpu()),
        "line_energy": float(terms["line_energy"][0].cpu()),
        "area_error": float(torch.max(torch.abs(terms["area_error"][0] / targets)).cpu()),
        "penetration": float(terms["hard_penetration"][0].cpu()),
        "obstacle": obstacle_center(t, args.max_shear)[0].cpu().numpy(),
    }


def draw_state(ax: plt.Axes, state: Dict[str, np.ndarray | float | str], args: argparse.Namespace, title: str | None = None) -> None:
    topology = OLD if state["topology"] == "old" else NEW
    coords = state["coords"]
    index = vertex_index(topology)
    ax.set_aspect("equal")
    ax.axis("off")
    for face in FACES:
        poly = coords[[index[name] for name in topology.faces[face]], :]
        ax.add_patch(Polygon(poly, closed=True, facecolor=COLORS[face], edgecolor="#3a3a3a", lw=1.2, alpha=0.58))
        center = poly.mean(axis=0)
        ax.text(center[0], center[1], face, ha="center", va="center", fontsize=9, weight="bold")

    for a, b in topology.edges:
        pa = coords[index[a]]
        pb = coords[index[b]]
        central = set((a, b)) == set(topology.central)
        ax.plot([pa[0], pb[0]], [pa[1], pb[1]], color="#0057b8" if central else "#222222", lw=3.8 if central else 1.8)

    ax.scatter(coords[: len(BOUNDARY), 0], coords[: len(BOUNDARY), 1], s=22, marker="s", color="#111111", zorder=8)
    ax.scatter(coords[len(BOUNDARY) :, 0], coords[len(BOUNDARY) :, 1], s=42, color="#d21d2b", zorder=9)
    obs = np.asarray(state["obstacle"])
    ax.add_patch(Circle(obs, args.obstacle_radius, fc="#bdbdbd", ec="#565656", lw=1.3, alpha=0.90, zorder=10))
    ax.add_patch(Circle(obs, args.obstacle_radius + args.clearance, fc="none", ec="#777777", lw=1.0, ls="--", zorder=10))

    txt = (
        f"t {state['time']:.2f} | tau {state['tau']:.2f}\n"
        f"phase {state['topology']}\n"
        f"L* {state['central_length']:.3f}\n"
        f"area err {state['area_error']:.2e}"
    )
    ax.text(
        0.02,
        0.98,
        txt,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=8.5,
        bbox={"boxstyle": "round,pad=0.28", "fc": "white", "ec": "#d6d6d6", "alpha": 0.92},
    )
    if title:
        ax.set_title(title, fontsize=12)

    xy = np.vstack((coords, obs[None, :]))
    mn = xy.min(axis=0) - 0.45
    mx = xy.max(axis=0) + 0.45
    ax.set_xlim(mn[0], mx[0])
    ax.set_ylim(mn[1], mx[1])


def save_outputs(model: T1PINN, history: List[Dict[str, float]], args: argparse.Namespace, outdir: Path, device: torch.device) -> None:
    states = [eval_state(model, float(t), args, device) for t in np.linspace(0.0, 1.0, args.frames)]
    tau = float(model.tau().detach().cpu())
    picks = [0.0, max(0.0, tau - 0.05), min(1.0, tau + 0.04), min(1.0, tau + 0.18)]
    titles = ["initial old complex", "edge collapse", "new topology", "post-event relaxation"]
    fig, axes = plt.subplots(1, 4, figsize=(18, 4.8), constrained_layout=True)
    fig.suptitle("Self-supervised Surface-Evolver-style PINN for a 2D foam T1", fontsize=15)
    for ax, t, title in zip(axes, picks, titles):
        draw_state(ax, eval_state(model, float(t), args, device), args, title)
    fig.savefig(outdir / "se_pinn_keyframes.png", dpi=220)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.3, 5.3))

    def update(i: int):
        ax.clear()
        draw_state(ax, states[i], args)
        return []

    ani = FuncAnimation(fig, update, frames=len(states), interval=70, blit=False)
    ani.save(outdir / "se_pinn_animation.gif", writer=PillowWriter(fps=14), dpi=135)
    plt.close(fig)

    time = np.array([s["time"] for s in states], dtype=float)
    central = np.array([s["central_length"] for s in states], dtype=float)
    area = np.array([s["area_error"] for s in states], dtype=float)
    penetration = np.array([s["penetration"] for s in states], dtype=float)
    line = np.array([s["line_energy"] for s in states], dtype=float)

    hist_epoch = np.array([h["epoch"] for h in history], dtype=float)
    hist_loss = np.array([h["loss"] for h in history], dtype=float)
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.8), constrained_layout=True)
    axes = axes.ravel()
    axes[0].semilogy(hist_epoch, hist_loss + 1.0e-12, color="#222222", lw=1.8)
    axes[0].set_title("PINN training objective")
    axes[0].set_xlabel("epoch")
    axes[0].set_ylabel("loss")

    axes[1].plot(time, central, color="#0057b8", lw=2.0)
    axes[1].axvline(tau, color="#d21d2b", ls="--", lw=1.4)
    axes[1].set_title("active central film")
    axes[1].set_xlabel("time")
    axes[1].set_ylabel("length")

    axes[2].plot(time, area, label="max area error", color="#b45f06", lw=2.0)
    axes[2].plot(time, penetration, label="max obstacle penetration", color="#9b1c31", lw=2.0)
    axes[2].axvline(tau, color="#d21d2b", ls="--", lw=1.4)
    axes[2].set_title("constraints")
    axes[2].set_xlabel("time")
    axes[2].legend(frameon=False)

    axes[3].plot(time, line, color="#24693d", lw=2.0)
    axes[3].axvline(tau, color="#d21d2b", ls="--", lw=1.4)
    axes[3].set_title("film-length energy")
    axes[3].set_xlabel("time")
    axes[3].set_ylabel("energy")
    for ax in axes:
        ax.grid(alpha=0.25)
    fig.savefig(outdir / "se_pinn_diagnostics.png", dpi=220)
    plt.close(fig)

    with (outdir / "se_pinn_training_history.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(history[0].keys()))
        writer.writeheader()
        writer.writerows(history)

    with (outdir / "se_pinn_trajectory.csv").open("w", newline="", encoding="utf-8") as f:
        fieldnames = ["time", "tau", "topology", "central_length", "line_energy", "area_error", "penetration"]
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for s in states:
            writer.writerow({k: s[k] for k in fieldnames})

    write_notes(outdir / "MODEL_NOTES.md", model, history[-1], args)
    write_fe_file(outdir / "surface_evolver_style_reference.fe", args)


def write_notes(path: Path, model: T1PINN, final_log: Dict[str, float], args: argparse.Namespace) -> None:
    tau = float(model.tau().detach().cpu())
    text = f"""# Surface-Evolver-style PINN

This run does not call Surface Evolver and does not use trajectory labels.
The neural networks predict vertex coordinates and face pressures from time.
The self-supervised loss encodes the same 2D string-model ingredients used in
Surface Evolver foam examples: film length energy, body area constraints, and
topological T1 branch switching.

Physical state:

- old topology: top/bottom bubbles share the central film.
- new topology: left/right bubbles share the central film.
- faces are explicit bubble bodies, not a plotted skeleton.
- learned event time tau: {tau:.6f}

Final training values:

- loss: {final_log['loss']:.6e}
- old_force: {final_log['old_force']:.6e}
- new_force: {final_log['new_force']:.6e}
- area: {final_log['area']:.6e}
- boundary: {final_log['boundary']:.6e}
- obstacle: {final_log['obstacle']:.6e}
- event: {final_log['event']:.6e}
- old_l_tau: {final_log['old_l_tau']:.6e}
- new_l_tau: {final_log['new_l_tau']:.6e}

Important limitation:

This is the correct PINN formulation layer for a local 2D foam T1, but it is
still a small local cellular complex.  A paper-level result should extend this
same loss to a larger foam cluster, add robust half-edge topology operations,
and validate predicted T1 time/vertex paths against experiment or a trusted
Surface Evolver benchmark.
"""
    path.write_text(text, encoding="utf-8")


def write_fe_file(path: Path, args: argparse.Namespace) -> None:
    # A readable reference file showing the same old topology in Surface
    # Evolver's string-model language.  It is not used as training data.
    pts = base_boundary_np()
    c1 = np.array([-0.46, 0.0])
    c2 = np.array([0.46, 0.0])
    vertices = np.vstack([pts, c1, c2])
    edge_lines = []
    for i, (a, b) in enumerate(OLD.edges, start=1):
        ia = OLD.vertices.index(a) + 1
        ib = OLD.vertices.index(b) + 1
        edge_lines.append(f"{i} {ia} {ib}")
    face_defs = {
        "top": [1, 2, 12, -11, -9],
        "right": [3, 4, 13, -12],
        "bottom": [5, 6, 10, 11, -13],
        "left": [7, 8, 9, -10],
    }
    text = ["// Reference old-topology foam complex generated by foam_surface_evolver_pinn.py", "STRING", "space_dimension 2", "", "vertices"]
    for i, p in enumerate(vertices, start=1):
        text.append(f"{i} {p[0]:.8f} {p[1]:.8f}")
    text.extend(["", "edges"])
    text.extend(edge_lines)
    text.extend(["", "faces"])
    for i, face in enumerate(FACES, start=1):
        text.append(f"{i} " + " ".join(str(e) for e in face_defs[face]))
    text.extend(["", "bodies"])
    for i in range(1, 5):
        text.append(f"{i} {i} volume 1")
    text.extend(["", "read", "gogo := { g 5; o; g 20; r; g 20 }", ""])
    path.write_text("\n".join(text), encoding="utf-8")


def train(args: argparse.Namespace) -> Tuple[T1PINN, List[Dict[str, float]], torch.device]:
    seed = args.seed
    torch.manual_seed(seed)
    np.random.seed(seed)
    device = torch.device("cuda" if torch.cuda.is_available() and not args.cpu else "cpu")
    model = T1PINN(hidden=args.hidden, layers=args.layers).to(device)
    targets = target_areas(device, torch.float32, args.max_shear)
    optimizer = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=args.weight_decay)
    history: List[Dict[str, float]] = []
    for epoch in range(1, args.epochs + 1):
        optimizer.zero_grad(set_to_none=True)
        terms = loss_batch(model, targets, args, device)
        terms["loss"].backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), args.grad_clip)
        optimizer.step()
        if epoch == 1 or epoch % args.log_every == 0 or epoch == args.epochs:
            row = {k: float(v.detach().cpu()) for k, v in terms.items() if torch.is_tensor(v) and v.ndim == 0}
            row["epoch"] = epoch
            history.append(row)
            print(
                f"epoch {epoch:05d} loss {row['loss']:.4e} tau {row['tau']:.4f} "
                f"oldL {row['old_l_tau']:.4f} newL {row['new_l_tau']:.4f} "
                f"force {row['old_force'] + row['new_force']:.3e} area {row['area']:.3e}"
            )
    return model, history, device


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Self-supervised Surface-Evolver-style PINN for a local foam T1.")
    parser.add_argument("--outdir", default="outputs/foam_surface_evolver_pinn")
    parser.add_argument("--epochs", type=int, default=2500)
    parser.add_argument("--collocation", type=int, default=64)
    parser.add_argument("--frames", type=int, default=120)
    parser.add_argument("--hidden", type=int, default=96)
    parser.add_argument("--layers", type=int, default=4)
    parser.add_argument("--lr", type=float, default=1.4e-3)
    parser.add_argument("--weight-decay", type=float, default=1.0e-6)
    parser.add_argument("--grad-clip", type=float, default=10.0)
    parser.add_argument("--log-every", type=int, default=100)
    parser.add_argument("--seed", type=int, default=7)
    parser.add_argument("--cpu", action="store_true")

    parser.add_argument("--max-shear", type=float, default=0.82)
    parser.add_argument("--obstacle-radius", type=float, default=0.22)
    parser.add_argument("--clearance", type=float, default=0.025)
    parser.add_argument("--critical-length", type=float, default=0.055)
    parser.add_argument("--nucleation-length", type=float, default=0.055)
    parser.add_argument("--energy-margin", type=float, default=0.0)

    parser.add_argument("--boundary-weight", type=float, default=35.0)
    parser.add_argument("--obstacle-weight", type=float, default=120.0)
    parser.add_argument("--force-loss-weight", type=float, default=1.0)
    parser.add_argument("--area-loss-weight", type=float, default=80.0)
    parser.add_argument("--boundary-loss-weight", type=float, default=20.0)
    parser.add_argument("--obstacle-loss-weight", type=float, default=20.0)
    parser.add_argument("--pressure-loss-weight", type=float, default=1.0e-3)
    parser.add_argument("--event-loss-weight", type=float, default=40.0)
    parser.add_argument("--init-loss-weight", type=float, default=15.0)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    model, history, device = train(args)
    save_outputs(model, history, args, outdir, device)
    print(f"saved: {outdir}")
    print(f"tau: {float(model.tau().detach().cpu()):.6f}")


if __name__ == "__main__":
    main()
