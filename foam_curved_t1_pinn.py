"""
Self-supervised PINN for a complete local curved-film foam T1 event.

The PINN is the continuous solver: neural networks output Plateau/boundary
vertices, liquid-film curve shapes, bubble pressures, and event probabilities.
Training uses only physics residuals, not trajectory labels and not Surface
Evolver-generated data.  The T1 itself is a discrete topology flip between two
cellular complexes.

Outputs:
  outputs/foam_curved_t1_pinn/pinn_curved_t1_animation.gif
  outputs/foam_curved_t1_pinn/pinn_curved_t1_keyframes.png
  outputs/foam_curved_t1_pinn/pinn_curved_t1_diagnostics.png
  outputs/foam_curved_t1_pinn/pinn_training_history.csv
  outputs/foam_curved_t1_pinn/pinn_t1_trajectory.csv
  outputs/foam_curved_t1_pinn/PINN_MODEL_NOTES.md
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
from torch import nn


FACES = ("top", "right", "bottom", "left")
FACE_COLORS = {
    "top": "#8fd0ff",
    "right": "#ffbe7a",
    "bottom": "#a7df8e",
    "left": "#d7b7ff",
}


@dataclass(frozen=True)
class Film:
    name: str
    a: str
    b: str
    left: str | None
    right: str | None


@dataclass(frozen=True)
class PhaseTopology:
    name: str
    nodes: Tuple[str, ...]
    films: Tuple[Film, ...]
    face_cycles: Dict[str, Tuple[Tuple[str, int], ...]]
    central_film: str


BOUNDARY_NODES = ("P0", "P1", "P2", "P3", "P4", "P5", "P6", "P7")


OLD = PhaseTopology(
    name="old",
    nodes=BOUNDARY_NODES + ("C1", "C2"),
    films=(
        Film("B01", "P0", "P1", None, "top"),
        Film("B12", "P1", "P2", None, "top"),
        Film("B23", "P2", "P3", None, "right"),
        Film("B34", "P3", "P4", None, "right"),
        Film("B45", "P4", "P5", None, "bottom"),
        Film("B56", "P5", "P6", None, "bottom"),
        Film("B67", "P6", "P7", None, "left"),
        Film("B70", "P7", "P0", None, "left"),
        Film("Ltop", "P0", "C1", "left", "top"),
        Film("Lbottom", "P6", "C1", "bottom", "left"),
        Film("center", "C1", "C2", "bottom", "top"),
        Film("Rtop", "P2", "C2", "top", "right"),
        Film("Rbottom", "P4", "C2", "right", "bottom"),
    ),
    face_cycles={
        "top": (("B01", 1), ("B12", 1), ("Rtop", 1), ("center", -1), ("Ltop", -1)),
        "right": (("B23", 1), ("B34", 1), ("Rbottom", 1), ("Rtop", -1)),
        "bottom": (("B45", 1), ("B56", 1), ("Lbottom", 1), ("center", 1), ("Rbottom", -1)),
        "left": (("B67", 1), ("B70", 1), ("Ltop", 1), ("Lbottom", -1)),
    },
    central_film="center",
)


NEW = PhaseTopology(
    name="new",
    nodes=BOUNDARY_NODES + ("U", "D"),
    films=(
        Film("B01", "P0", "P1", None, "top"),
        Film("B12", "P1", "P2", None, "top"),
        Film("B23", "P2", "P3", None, "right"),
        Film("B34", "P3", "P4", None, "right"),
        Film("B45", "P4", "P5", None, "bottom"),
        Film("B56", "P5", "P6", None, "bottom"),
        Film("B67", "P6", "P7", None, "left"),
        Film("B70", "P7", "P0", None, "left"),
        Film("LU", "P0", "U", "left", "top"),
        Film("RU", "P2", "U", "top", "right"),
        Film("center", "U", "D", "left", "right"),
        Film("LD", "P6", "D", "bottom", "left"),
        Film("RD", "P4", "D", "right", "bottom"),
    ),
    face_cycles={
        "top": (("B01", 1), ("B12", 1), ("RU", 1), ("LU", -1)),
        "right": (("B23", 1), ("B34", 1), ("RD", 1), ("center", -1), ("RU", -1)),
        "bottom": (("B45", 1), ("B56", 1), ("LD", 1), ("RD", -1)),
        "left": (("B67", 1), ("B70", 1), ("LU", 1), ("center", 1), ("LD", -1)),
    },
    central_film="center",
)


def base_boundary(device: torch.device, dtype: torch.dtype) -> torch.Tensor:
    return torch.tensor(
        [
            [-1.25, 1.00],
            [0.00, 1.08],
            [1.25, 1.00],
            [1.40, 0.00],
            [1.25, -1.00],
            [0.00, -1.08],
            [-1.25, -1.00],
            [-1.40, 0.00],
        ],
        device=device,
        dtype=dtype,
    )


def node_index(topology: PhaseTopology) -> Dict[str, int]:
    return {name: i for i, name in enumerate(topology.nodes)}


def film_index(topology: PhaseTopology) -> Dict[str, int]:
    return {film.name: i for i, film in enumerate(topology.films)}


def shear_boundary(t: torch.Tensor, args: argparse.Namespace) -> torch.Tensor:
    pts = base_boundary(t.device, t.dtype)
    gamma = args.max_shear * t[:, 0]
    y = pts[None, :, 1].repeat(t.shape[0], 1)
    x = pts[None, :, 0].repeat(t.shape[0], 1) + gamma[:, None] * y
    return torch.stack((x, y), dim=2)


def obstacle_center(t: torch.Tensor, args: argparse.Namespace) -> torch.Tensor:
    # Prescribed solid boundary, not a label trajectory.
    x = 1.95 - 0.36 * t[:, 0]
    y = 0.03 * torch.sin(math.pi * t[:, 0])
    return torch.stack((x, y), dim=1)


def unit(v: torch.Tensor, eps: float = 1.0e-9) -> torch.Tensor:
    return v / torch.sqrt(torch.sum(v * v, dim=-1, keepdim=True) + eps)


def rotate90(v: torch.Tensor) -> torch.Tensor:
    return torch.stack((-v[..., 1], v[..., 0]), dim=-1)


class CurvedPhasePINN(nn.Module):
    def __init__(self, topology: PhaseTopology, hidden: int, layers: int, samples: int):
        super().__init__()
        self.topology = topology
        self.samples = samples
        self.phase_id = 0 if topology.name == "old" else 1
        self.node_count = len(topology.nodes)
        self.film_count = len(topology.films)

        node_in = 5
        node_out = self.node_count * 2 + len(FACES) + 1
        node_blocks: List[nn.Module] = [nn.Linear(node_in, hidden), nn.Tanh()]
        for _ in range(layers - 1):
            node_blocks += [nn.Linear(hidden, hidden), nn.Tanh()]
        node_blocks.append(nn.Linear(hidden, node_out))
        self.node_net = nn.Sequential(*node_blocks)

        curve_in = 5 + 1 + self.film_count + 1
        curve_blocks: List[nn.Module] = [nn.Linear(curve_in, hidden), nn.SiLU()]
        for _ in range(layers - 1):
            curve_blocks += [nn.Linear(hidden, hidden), nn.SiLU()]
        curve_blocks.append(nn.Linear(hidden, 1))
        self.curve_net = nn.Sequential(*curve_blocks)

        for module in self.modules():
            if isinstance(module, nn.Linear):
                nn.init.xavier_uniform_(module.weight, gain=0.75)
                nn.init.zeros_(module.bias)

    def time_features(self, t: torch.Tensor) -> torch.Tensor:
        return torch.cat(
            [
                t,
                torch.sin(math.pi * t),
                torch.cos(math.pi * t),
                torch.sin(2.0 * math.pi * t),
                torch.cos(2.0 * math.pi * t),
            ],
            dim=1,
        )

    def reference_nodes(self, t: torch.Tensor, args: argparse.Namespace) -> torch.Tensor:
        boundary = shear_boundary(t, args)
        coords: List[torch.Tensor] = []
        for name in self.topology.nodes:
            if name in BOUNDARY_NODES:
                coords.append(boundary[:, BOUNDARY_NODES.index(name), :])
            elif self.topology.name == "old":
                shrink = torch.clamp(1.0 - 1.22 * t[:, 0], min=0.06)
                c1 = torch.stack((-0.43 * shrink, -0.08 * t[:, 0]), dim=1)
                c2 = torch.stack((0.43 * shrink, 0.08 * t[:, 0]), dim=1)
                coords.append(c1 if name == "C1" else c2)
            else:
                open_len = torch.clamp((t[:, 0] - 0.58) / 0.38, min=0.06, max=1.0)
                u = torch.stack((-0.04 + 0.04 * t[:, 0], 0.07 + 0.42 * open_len), dim=1)
                d = torch.stack((0.04 - 0.04 * t[:, 0], -0.07 - 0.42 * open_len), dim=1)
                coords.append(u if name == "U" else d)
        return torch.stack(coords, dim=1)

    def forward_nodes(self, t: torch.Tensor, args: argparse.Namespace) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        raw = self.node_net(self.time_features(t))
        node_raw = raw[:, : self.node_count * 2].reshape(t.shape[0], self.node_count, 2)
        pressures = 1.8 * torch.tanh(raw[:, self.node_count * 2 : self.node_count * 2 + len(FACES)])
        event_prob = torch.sigmoid(raw[:, -1])
        reference = self.reference_nodes(t, args)
        delta = args.node_delta_scale * torch.tanh(node_raw)
        nodes = reference + delta
        return nodes, pressures, event_prob

    def curves(self, t: torch.Tensor, args: argparse.Namespace) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        nodes, pressures, event_prob = self.forward_nodes(t, args)
        idx = node_index(self.topology)
        batch = t.shape[0]
        s = torch.linspace(0.0, 1.0, self.samples, device=t.device, dtype=t.dtype)
        s_grid = s[None, :, None].repeat(batch, 1, 1)
        films = []
        for j, film in enumerate(self.topology.films):
            a = nodes[:, idx[film.a], :]
            b = nodes[:, idx[film.b], :]
            line = (1.0 - s_grid) * a[:, None, :] + s_grid * b[:, None, :]
            tangent = unit(b - a)
            normal = rotate90(tangent)[:, None, :]
            one_hot = torch.zeros(batch, self.samples, self.film_count, device=t.device, dtype=t.dtype)
            one_hot[:, :, j] = 1.0
            phase = torch.full((batch, self.samples, 1), float(self.phase_id), device=t.device, dtype=t.dtype)
            tf = self.time_features(t)[:, None, :].repeat(1, self.samples, 1)
            curve_input = torch.cat((tf, s_grid, one_hot, phase), dim=2)
            amp = args.curve_delta_scale * torch.tanh(self.curve_net(curve_input.reshape(-1, curve_input.shape[-1])))
            amp = amp.reshape(batch, self.samples, 1)
            # Endpoints remain exactly shared nodes; interior points can curve.
            shape = torch.sin(math.pi * s_grid)
            films.append(line + shape * amp * normal)
        return torch.stack(films, dim=1), pressures, event_prob


class CurvedT1PINN(nn.Module):
    def __init__(self, hidden: int, layers: int, samples: int):
        super().__init__()
        self.old = CurvedPhasePINN(OLD, hidden, layers, samples)
        self.new = CurvedPhasePINN(NEW, hidden, layers, samples)
        self.tau_raw = nn.Parameter(torch.tensor(0.80))

    def tau(self) -> torch.Tensor:
        return 0.48 + 0.36 * torch.sigmoid(self.tau_raw)


def directed_film_points(curves: torch.Tensor, topology: PhaseTopology, film_name: str, direction: int) -> torch.Tensor:
    pts = curves[:, film_index(topology)[film_name], :, :]
    if direction < 0:
        pts = torch.flip(pts, dims=[1])
    return pts


def face_curve_points(curves: torch.Tensor, topology: PhaseTopology, face: str) -> torch.Tensor:
    chunks = []
    for k, (film_name, direction) in enumerate(topology.face_cycles[face]):
        pts = directed_film_points(curves, topology, film_name, direction)
        if k > 0:
            pts = pts[:, 1:, :]
        chunks.append(pts)
    return torch.cat(chunks, dim=1)


def signed_area(poly: torch.Tensor) -> torch.Tensor:
    x = poly[:, :, 0]
    y = poly[:, :, 1]
    return 0.5 * torch.sum(x * torch.roll(y, shifts=-1, dims=1) - y * torch.roll(x, shifts=-1, dims=1), dim=1)


def all_face_areas(curves: torch.Tensor, topology: PhaseTopology) -> torch.Tensor:
    areas = []
    for face in FACES:
        a = signed_area(face_curve_points(curves, topology, face))
        areas.append(torch.sqrt(a * a + 1.0e-10))
    return torch.stack(areas, dim=1)


def segment_lengths(curve: torch.Tensor) -> torch.Tensor:
    d = curve[:, 1:, :] - curve[:, :-1, :]
    return torch.sqrt(torch.sum(d * d, dim=2) + 1.0e-10)


def film_lengths(curves: torch.Tensor) -> torch.Tensor:
    return torch.stack([segment_lengths(curves[:, i]).sum(dim=1) for i in range(curves.shape[1])], dim=1)


def discrete_curvature(curve: torch.Tensor) -> torch.Tensor:
    d1 = curve[:, 1:-1, :] - curve[:, :-2, :]
    d2 = curve[:, 2:, :] - curve[:, 1:-1, :]
    u1 = unit(d1)
    u2 = unit(d2)
    turn = u2 - u1
    ds = 0.5 * (
        torch.sqrt(torch.sum(d1 * d1, dim=2) + 1.0e-10)
        + torch.sqrt(torch.sum(d2 * d2, dim=2) + 1.0e-10)
    )
    signed = u1[:, :, 0] * u2[:, :, 1] - u1[:, :, 1] * u2[:, :, 0]
    return signed / (ds + 1.0e-6)


def pressure_jump(pressures: torch.Tensor, film: Film) -> torch.Tensor:
    face_to_i = {face: i for i, face in enumerate(FACES)}
    left = torch.zeros(pressures.shape[0], device=pressures.device, dtype=pressures.dtype)
    right = torch.zeros_like(left)
    if film.left is not None:
        left = pressures[:, face_to_i[film.left]]
    if film.right is not None:
        right = pressures[:, face_to_i[film.right]]
    return left - right


def young_laplace_loss(curves: torch.Tensor, pressures: torch.Tensor, topology: PhaseTopology, gamma: float) -> torch.Tensor:
    losses = []
    for i, film in enumerate(topology.films):
        # Boundary films are constrained mostly by loading; include them weakly.
        weight = 0.25 if film.left is None or film.right is None else 1.0
        kappa = discrete_curvature(curves[:, i, :, :])
        jump = pressure_jump(pressures, film)[:, None]
        losses.append(weight * torch.mean((gamma * kappa - jump) ** 2))
    return torch.stack(losses).mean()


def plateau_residual(curves: torch.Tensor, topology: PhaseTopology) -> torch.Tensor:
    incident: Dict[str, List[torch.Tensor]] = {name: [] for name in topology.nodes}
    for i, film in enumerate(topology.films):
        curve = curves[:, i, :, :]
        incident[film.a].append(unit(curve[:, 1, :] - curve[:, 0, :]))
        incident[film.b].append(unit(curve[:, -2, :] - curve[:, -1, :]))
    losses = []
    for name, vectors in incident.items():
        if len(vectors) >= 3:
            resultant = torch.stack(vectors, dim=0).sum(dim=0)
            losses.append(torch.mean(torch.sum(resultant * resultant, dim=1)))
    if not losses:
        return torch.tensor(0.0, device=curves.device, dtype=curves.dtype)
    return torch.stack(losses).mean()


def boundary_loss(curves: torch.Tensor, topology: PhaseTopology, t: torch.Tensor, args: argparse.Namespace) -> torch.Tensor:
    boundary = shear_boundary(t, args)
    idx = {name: i for i, name in enumerate(BOUNDARY_NODES)}
    losses = []
    for i, film in enumerate(topology.films):
        curve = curves[:, i, :, :]
        if film.name.startswith("B"):
            a = boundary[:, idx[film.a], :]
            b = boundary[:, idx[film.b], :]
            s = torch.linspace(0.0, 1.0, curve.shape[1], device=curve.device, dtype=curve.dtype)[None, :, None]
            target = (1.0 - s) * a[:, None, :] + s * b[:, None, :]
            losses.append(torch.mean((curve - target) ** 2))
    return torch.stack(losses).mean()


def obstacle_loss(curves: torch.Tensor, t: torch.Tensor, args: argparse.Namespace) -> Tuple[torch.Tensor, torch.Tensor]:
    center = obstacle_center(t, args)[:, None, None, :]
    dist = torch.sqrt(torch.sum((curves - center) ** 2, dim=3) + 1.0e-10)
    signed = args.obstacle_radius + args.clearance - dist
    smooth = torch.nn.functional.softplus(35.0 * signed) / 35.0
    hard = torch.clamp(args.obstacle_radius - dist, min=0.0)
    return torch.mean(smooth * smooth), torch.max(hard)


def central_metrics(curves: torch.Tensor, topology: PhaseTopology) -> Tuple[torch.Tensor, torch.Tensor]:
    c = curves[:, film_index(topology)[topology.central_film], :, :]
    length = segment_lengths(c).sum(dim=1)
    mid = c[:, c.shape[1] // 2, :]
    return length, mid


def target_areas(model: CurvedT1PINN, args: argparse.Namespace, device: torch.device) -> torch.Tensor:
    with torch.no_grad():
        t0 = torch.zeros(1, 1, device=device)
        curves, _, _ = model.old.curves(t0, args)
        return all_face_areas(curves, OLD)[0].detach()


def phase_loss(
    phase_net: CurvedPhasePINN,
    topology: PhaseTopology,
    t: torch.Tensor,
    area_target: torch.Tensor,
    args: argparse.Namespace,
) -> Dict[str, torch.Tensor]:
    curves, pressures, event_prob = phase_net.curves(t, args)
    lengths = film_lengths(curves)
    area = all_face_areas(curves, topology)
    yl = young_laplace_loss(curves, pressures, topology, args.gamma)
    plateau = plateau_residual(curves, topology)
    area_loss = torch.mean(((area - area_target[None, :]) / (area_target[None, :] + 1.0e-8)) ** 2)
    boundary = boundary_loss(curves, topology, t, args)
    obs, penetration = obstacle_loss(curves, t, args)
    line_energy = torch.mean(torch.sum(lengths, dim=1))
    pressure_reg = torch.mean(pressures * pressures)
    return {
        "curves": curves,
        "pressures": pressures,
        "event_prob": event_prob,
        "line": line_energy,
        "young_laplace": yl,
        "plateau": plateau,
        "area": area_loss,
        "boundary": boundary,
        "obstacle": obs,
        "penetration": penetration,
        "pressure_reg": pressure_reg,
    }


def loss_batch(model: CurvedT1PINN, area_target: torch.Tensor, args: argparse.Namespace, device: torch.device) -> Dict[str, torch.Tensor]:
    n = args.collocation
    grid = torch.linspace(0.0, 1.0, n, device=device).reshape(-1, 1)
    jitter = (torch.rand_like(grid) - 0.5) / max(n, 1)
    grid = torch.clamp(grid + jitter, 0.0, 1.0)
    tau = model.tau()
    t_old = tau * grid
    t_new = tau + (1.0 - tau) * grid

    old = phase_loss(model.old, OLD, t_old, area_target, args)
    new = phase_loss(model.new, NEW, t_new, area_target, args)

    tau_t = tau.reshape(1, 1)
    old_tau = phase_loss(model.old, OLD, tau_t, area_target, args)
    new_tau = phase_loss(model.new, NEW, tau_t, area_target, args)
    old_len, old_mid = central_metrics(old_tau["curves"], OLD)
    new_len, new_mid = central_metrics(new_tau["curves"], NEW)
    event_loss = (
        ((old_len - args.critical_length) / args.critical_length) ** 2
        + ((new_len - args.nucleation_length) / args.nucleation_length) ** 2
        + torch.mean((old_mid - new_mid) ** 2) / (args.critical_length**2)
        + (1.0 - old_tau["event_prob"]) ** 2
        + (1.0 - new_tau["event_prob"]) ** 2
    ).mean()

    early_t = torch.zeros(1, 1, device=device)
    old_zero = phase_loss(model.old, OLD, early_t, area_target, args)
    init_event_loss = torch.mean(old_zero["event_prob"] ** 2)

    total = (
        args.line_weight * (old["line"] + new["line"])
        + args.yl_weight * (old["young_laplace"] + new["young_laplace"])
        + args.plateau_weight * (old["plateau"] + new["plateau"])
        + args.area_weight * (old["area"] + new["area"])
        + args.boundary_weight * (old["boundary"] + new["boundary"])
        + args.obstacle_weight * (old["obstacle"] + new["obstacle"])
        + args.pressure_weight * (old["pressure_reg"] + new["pressure_reg"])
        + args.event_weight * event_loss
        + args.init_event_weight * init_event_loss
    )
    return {
        "loss": total.squeeze(),
        "line": old["line"] + new["line"],
        "young_laplace": old["young_laplace"] + new["young_laplace"],
        "plateau": old["plateau"] + new["plateau"],
        "area": old["area"] + new["area"],
        "boundary": old["boundary"] + new["boundary"],
        "obstacle": old["obstacle"] + new["obstacle"],
        "pressure": old["pressure_reg"] + new["pressure_reg"],
        "event": event_loss,
        "init_event": init_event_loss,
        "tau": tau.detach(),
        "old_l_tau": old_len.detach()[0],
        "new_l_tau": new_len.detach()[0],
        "max_penetration": torch.maximum(old["penetration"], new["penetration"]).detach(),
    }


@torch.no_grad()
def eval_state(model: CurvedT1PINN, t_value: float, area_target: torch.Tensor, args: argparse.Namespace, device: torch.device) -> Dict[str, object]:
    tau = float(model.tau().cpu())
    topology = OLD if t_value <= tau else NEW
    net = model.old if topology.name == "old" else model.new
    t = torch.tensor([[t_value]], device=device)
    terms = phase_loss(net, topology, t, area_target, args)
    curves = terms["curves"]
    length, _ = central_metrics(curves, topology)
    area = all_face_areas(curves, topology)
    return {
        "time": t_value,
        "tau": tau,
        "topology": topology.name,
        "curves": curves[0].cpu().numpy(),
        "central_length": float(length[0].cpu()),
        "event_prob": float(terms["event_prob"][0].cpu()),
        "young_laplace": float(terms["young_laplace"].cpu()),
        "plateau": float(terms["plateau"].cpu()),
        "area_error": float(torch.max(torch.abs((area[0] - area_target) / (area_target + 1.0e-8))).cpu()),
        "obstacle": float(terms["obstacle"].cpu()),
        "penetration": float(terms["penetration"].cpu()),
        "obstacle_center": obstacle_center(t, args)[0].cpu().numpy(),
    }


def draw_state(ax: plt.Axes, state: Dict[str, object], args: argparse.Namespace, title: str | None = None) -> None:
    topology = OLD if state["topology"] == "old" else NEW
    curves_np = state["curves"]
    fidx = film_index(topology)
    ax.set_aspect("equal")
    ax.axis("off")

    for face in FACES:
        pieces = []
        for k, (film_name, direction) in enumerate(topology.face_cycles[face]):
            pts = curves_np[fidx[film_name]]
            if direction < 0:
                pts = pts[::-1]
            if k > 0:
                pts = pts[1:]
            pieces.append(pts)
        poly = np.vstack(pieces)
        ax.add_patch(Polygon(poly, closed=True, fc=FACE_COLORS[face], ec="none", alpha=0.48, zorder=1))
        c = poly.mean(axis=0)
        ax.text(c[0], c[1], face, ha="center", va="center", fontsize=9, weight="bold", zorder=5)

    for film in topology.films:
        pts = curves_np[fidx[film.name]]
        is_center = film.name == topology.central_film
        ax.plot(pts[:, 0], pts[:, 1], color="#0057b8" if is_center else "#222222", lw=3.5 if is_center else 1.7, zorder=4)
        if pts.shape[0] >= 8 and not film.name.startswith("B"):
            ax.scatter(pts[1:-1:4, 0], pts[1:-1:4, 1], s=6, color="#444444", alpha=0.45, zorder=5)

    obs = np.asarray(state["obstacle_center"])
    ax.add_patch(Circle(obs, args.obstacle_radius, fc="#bdbdbd", ec="#565656", lw=1.4, alpha=0.9, zorder=8))
    ax.add_patch(Circle(obs, args.obstacle_radius + args.clearance, fc="none", ec="#777777", ls="--", lw=1.0, zorder=8))
    all_pts = curves_np.reshape(-1, 2)
    ax.scatter(all_pts[:, 0], all_pts[:, 1], s=4, color="#333333", alpha=0.12, zorder=3)
    ax.text(
        0.02,
        0.98,
        f"t {state['time']:.2f} | tau {state['tau']:.2f}\n"
        f"phase {state['topology']} | q {state['event_prob']:.2f}\n"
        f"L* {state['central_length']:.3f}\n"
        f"YL {state['young_laplace']:.2e}",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=8,
        bbox={"boxstyle": "round,pad=0.28", "fc": "white", "ec": "#d8d8d8", "alpha": 0.92},
        zorder=10,
    )
    if title:
        ax.set_title(title, fontsize=12)
    xy = np.vstack([all_pts, obs[None, :]])
    mn = xy.min(axis=0) - 0.35
    mx = xy.max(axis=0) + 0.35
    ax.set_xlim(mn[0], mx[0])
    ax.set_ylim(mn[1], mx[1])


def save_outputs(model: CurvedT1PINN, history: List[Dict[str, float]], area_target: torch.Tensor, args: argparse.Namespace, device: torch.device, outdir: Path) -> None:
    states = [eval_state(model, float(t), area_target, args, device) for t in np.linspace(0.0, 1.0, args.frames)]
    tau = float(model.tau().detach().cpu())
    picks = [0.0, tau, min(1.0, tau + 0.04), min(1.0, tau + 0.18)]
    titles = ["initial", "edge collapse", "topology flip", "post-event"]
    fig, axes = plt.subplots(1, 4, figsize=(18, 4.8), constrained_layout=True)
    fig.suptitle("PINN curved-film local T1 with explicit discrete topology event", fontsize=15)
    for ax, t, title in zip(axes, picks, titles):
        draw_state(ax, eval_state(model, float(t), area_target, args, device), args, title)
    fig.savefig(outdir / "pinn_curved_t1_keyframes.png", dpi=220)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.2, 5.2))

    def update(i: int):
        ax.clear()
        draw_state(ax, states[i], args)
        return []

    ani = FuncAnimation(fig, update, frames=len(states), interval=70, blit=False)
    ani.save(outdir / "pinn_curved_t1_animation.gif", writer=PillowWriter(fps=14), dpi=135)
    plt.close(fig)

    times = np.array([s["time"] for s in states])
    center = np.array([s["central_length"] for s in states])
    yl = np.array([s["young_laplace"] for s in states])
    plateau = np.array([s["plateau"] for s in states])
    area = np.array([s["area_error"] for s in states])
    penetration = np.array([s["penetration"] for s in states])
    q = np.array([s["event_prob"] for s in states])

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.8), constrained_layout=True)
    axes = axes.ravel()
    axes[0].semilogy([h["epoch"] for h in history], [h["loss"] for h in history], color="#222222", lw=1.8)
    axes[0].set_title("PINN self-supervised training loss")
    axes[0].set_xlabel("epoch")
    axes[0].set_ylabel("loss")
    axes[1].plot(times, center, label="central film length", color="#0057b8", lw=2.0)
    axes[1].plot(times, q, label="event probability", color="#8a2be2", lw=1.6)
    axes[1].axvline(tau, color="#d21d2b", ls="--")
    axes[1].set_title("T1 event layer")
    axes[1].legend(frameon=False)
    axes[2].semilogy(times, yl + 1.0e-12, label="Young-Laplace", lw=1.8)
    axes[2].semilogy(times, plateau + 1.0e-12, label="Plateau", lw=1.8)
    axes[2].axvline(tau, color="#d21d2b", ls="--")
    axes[2].set_title("physics residuals")
    axes[2].legend(frameon=False)
    axes[3].plot(times, area, label="max area error", lw=1.8)
    axes[3].plot(times, penetration, label="max obstacle penetration", lw=1.8)
    axes[3].axvline(tau, color="#d21d2b", ls="--")
    axes[3].set_title("constraints")
    axes[3].legend(frameon=False)
    for ax in axes:
        ax.grid(alpha=0.25)
        ax.set_xlabel("time")
    fig.savefig(outdir / "pinn_curved_t1_diagnostics.png", dpi=220)
    plt.close(fig)

    with (outdir / "pinn_training_history.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(history[0].keys()))
        writer.writeheader()
        writer.writerows(history)

    with (outdir / "pinn_t1_trajectory.csv").open("w", newline="", encoding="utf-8") as f:
        fields = ["time", "tau", "topology", "central_length", "event_prob", "young_laplace", "plateau", "area_error", "obstacle", "penetration"]
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for s in states:
            writer.writerow({k: s[k] for k in fields})

    write_notes(outdir / "PINN_MODEL_NOTES.md", model, history[-1], args)


def write_notes(path: Path, model: CurvedT1PINN, final: Dict[str, float], args: argparse.Namespace) -> None:
    text = f"""# PINN curved-film local T1 model

This is a self-supervised PINN implementation.  It does not call Surface Evolver
and does not use Surface Evolver or experimental trajectories as training data.

What the neural networks output:

- liquid-film curve points r_e(s,t), with {args.samples} samples per film;
- Plateau/boundary vertex coordinates;
- bubble pressures p_i(t);
- event probability q(t).

Physics residuals used as the training objective:

- Young-Laplace: gamma * curvature = pressure jump;
- Plateau: vector sum of film tensions at three-film vertices;
- bubble area conservation;
- solid obstacle no-penetration;
- boundary/loading consistency;
- T1 event length and continuity residuals.

Discrete T1 handling:

- old topology: top/bottom share the central film;
- new topology: left/right share the central film;
- learned tau: {float(model.tau().detach().cpu()):.6f};
- topology switching is explicit and discrete, while each topology branch is a PINN solution.

Final logged training metrics:

- loss: {final['loss']:.6e}
- Young-Laplace: {final['young_laplace']:.6e}
- Plateau: {final['plateau']:.6e}
- area: {final['area']:.6e}
- obstacle: {final['obstacle']:.6e}
- event: {final['event']:.6e}
- old_l_tau: {final['old_l_tau']:.6e}
- new_l_tau: {final['new_l_tau']:.6e}
- max_penetration: {final['max_penetration']:.6e}

Limitations:

This is a complete local T1 prototype, not yet a multi-bubble cascade solver.
The next research step is to replace the fixed local old/new action with a
graph/beam-search event proposer over many candidate films.
"""
    path.write_text(text, encoding="utf-8")


def train(args: argparse.Namespace) -> Tuple[CurvedT1PINN, List[Dict[str, float]], torch.Tensor, torch.device]:
    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    device = torch.device("cuda" if torch.cuda.is_available() and not args.cpu else "cpu")
    model = CurvedT1PINN(args.hidden, args.layers, args.samples).to(device)
    area_ref = target_areas(model, args, device)
    optimizer = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=args.weight_decay)
    history: List[Dict[str, float]] = []
    for epoch in range(1, args.epochs + 1):
        optimizer.zero_grad(set_to_none=True)
        terms = loss_batch(model, area_ref, args, device)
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
                f"YL {row['young_laplace']:.3e} P {row['plateau']:.3e} A {row['area']:.3e}"
            )
    return model, history, area_ref, device


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="PINN curved-film local foam T1 with explicit discrete topology event.")
    p.add_argument("--outdir", default="outputs/foam_curved_t1_pinn")
    p.add_argument("--epochs", type=int, default=1800)
    p.add_argument("--collocation", type=int, default=40)
    p.add_argument("--frames", type=int, default=120)
    p.add_argument("--samples", type=int, default=16)
    p.add_argument("--hidden", type=int, default=96)
    p.add_argument("--layers", type=int, default=4)
    p.add_argument("--lr", type=float, default=1.2e-3)
    p.add_argument("--weight-decay", type=float, default=1.0e-6)
    p.add_argument("--grad-clip", type=float, default=10.0)
    p.add_argument("--log-every", type=int, default=100)
    p.add_argument("--seed", type=int, default=11)
    p.add_argument("--cpu", action="store_true")

    p.add_argument("--max-shear", type=float, default=0.80)
    p.add_argument("--gamma", type=float, default=1.0)
    p.add_argument("--obstacle-radius", type=float, default=0.16)
    p.add_argument("--clearance", type=float, default=0.02)
    p.add_argument("--critical-length", type=float, default=0.075)
    p.add_argument("--nucleation-length", type=float, default=0.075)
    p.add_argument("--node-delta-scale", type=float, default=0.22)
    p.add_argument("--curve-delta-scale", type=float, default=0.26)

    p.add_argument("--line-weight", type=float, default=0.03)
    p.add_argument("--yl-weight", type=float, default=4.0)
    p.add_argument("--plateau-weight", type=float, default=12.0)
    p.add_argument("--area-weight", type=float, default=90.0)
    p.add_argument("--boundary-weight", type=float, default=55.0)
    p.add_argument("--obstacle-weight", type=float, default=45.0)
    p.add_argument("--pressure-weight", type=float, default=2.0e-3)
    p.add_argument("--event-weight", type=float, default=45.0)
    p.add_argument("--init-event-weight", type=float, default=2.0)
    return p.parse_args()


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    model, history, area_ref, device = train(args)
    save_outputs(model, history, area_ref, args, device, outdir)
    print(f"saved: {outdir}")
    print(f"tau: {float(model.tau().detach().cpu()):.6f}")


if __name__ == "__main__":
    main()
