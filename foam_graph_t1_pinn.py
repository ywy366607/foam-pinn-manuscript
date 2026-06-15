"""Physics-informed graph transformer for a local quasi-2D foam T1 event.

This script does not use synthetic trajectories as labels. A graph transformer
directly predicts Plateau-vertex coordinates before and after a T1 event. The
training signal is self-supervised by dry-foam physics: equal-tension Plateau
force balance, boundary loading, obstacle non-penetration, old-edge collapse,
and T1 midpoint continuity.

The model is intentionally local because Fig. 2e is a local T1 mechanism. The
script is a research scaffold for extending the same losses to segmented
experimental graph sequences or larger foam networks.
"""

from __future__ import annotations

import argparse
import csv
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import matplotlib.pyplot as plt
import numpy as np
import torch
from matplotlib.animation import PillowWriter
from matplotlib.patches import Circle
from torch import nn
from torch.nn import functional as F


DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")
DTYPE = torch.float32


@dataclass
class GraphPINNConfig:
    epochs: int = 2500
    collocation: int = 128
    lr: float = 2.0e-3
    hidden: int = 96
    layers: int = 3
    heads: int = 4
    t1_threshold: float = 0.070
    obstacle_center: tuple[float, float] = (0.34, 0.0)
    obstacle_radius: float = 0.27
    film_clearance: float = 0.025
    compression: float = 0.70
    shear: float = 0.72
    min_anchor_length: float = 0.20
    min_new_edge_length: float = 0.07
    outdir: str = "outputs/foam_graph_t1_pinn"
    seed: int = 9


ANCHOR_COUNT = 4
INTERNAL_COUNT = 2
TOKEN_COUNT = ANCHOR_COUNT + INTERNAL_COUNT


def base_anchors(device: torch.device = DEVICE) -> torch.Tensor:
    return torch.tensor(
        [[-1.15, 0.64], [-1.15, -0.64], [0.86, 0.64], [0.86, -0.64]],
        dtype=DTYPE,
        device=device,
    )


def deformed_anchors(t: torch.Tensor, cfg: GraphPINNConfig) -> torch.Tensor:
    """Boundary loading path, batched over time t in [0, 1]."""
    base = base_anchors(t.device).unsqueeze(0).repeat(t.shape[0], 1, 1)
    x = base[..., 0]
    y = base[..., 1]
    side = torch.sign(x)
    tt = t[:, None]
    new_x = x - cfg.compression * tt * side + cfg.shear * tt * y
    new_y = y * (1.0 + 0.08 * tt)
    return torch.stack([new_x, new_y], dim=-1)


def topology_edges(phase: str) -> list[tuple[str, int, int]]:
    if phase == "H":
        return [
            ("anchor", 0, 0),
            ("anchor", 0, 1),
            ("node", 0, 1),
            ("anchor", 1, 2),
            ("anchor", 1, 3),
        ]
    if phase == "V":
        return [
            ("anchor", 0, 0),
            ("anchor", 0, 2),
            ("node", 0, 1),
            ("anchor", 1, 1),
            ("anchor", 1, 3),
        ]
    raise ValueError(f"unknown phase {phase!r}")


def topology_bias(phase: str, device: torch.device = DEVICE) -> torch.Tensor:
    """Attention bias: connected tokens can communicate more strongly."""
    bias = torch.full((TOKEN_COUNT, TOKEN_COUNT), -0.35, dtype=DTYPE, device=device)
    bias.fill_diagonal_(0.0)
    for kind, i, j in topology_edges(phase):
        a = ANCHOR_COUNT + i
        b = j if kind == "anchor" else ANCHOR_COUNT + j
        bias[a, b] = 0.35
        bias[b, a] = 0.35
    return bias


class EdgeBiasedAttention(nn.Module):
    def __init__(self, hidden: int, heads: int) -> None:
        super().__init__()
        if hidden % heads != 0:
            raise ValueError("hidden must be divisible by heads")
        self.hidden = hidden
        self.heads = heads
        self.dim = hidden // heads
        self.qkv = nn.Linear(hidden, 3 * hidden)
        self.proj = nn.Linear(hidden, hidden)
        self.norm1 = nn.LayerNorm(hidden)
        self.norm2 = nn.LayerNorm(hidden)
        self.ff = nn.Sequential(
            nn.Linear(hidden, 4 * hidden),
            nn.SiLU(),
            nn.Linear(4 * hidden, hidden),
        )

    def forward(self, x: torch.Tensor, bias: torch.Tensor) -> torch.Tensor:
        bsz, tokens, _ = x.shape
        y = self.norm1(x)
        qkv = self.qkv(y).reshape(bsz, tokens, 3, self.heads, self.dim)
        q, k, v = qkv.unbind(dim=2)
        q = q.transpose(1, 2)
        k = k.transpose(1, 2)
        v = v.transpose(1, 2)
        scores = (q @ k.transpose(-2, -1)) / math.sqrt(self.dim)
        scores = scores + bias[None, None, :, :]
        weights = scores.softmax(dim=-1)
        attended = weights @ v
        attended = attended.transpose(1, 2).reshape(bsz, tokens, self.hidden)
        x = x + self.proj(attended)
        x = x + self.ff(self.norm2(x))
        return x


class GraphT1PINN(nn.Module):
    def __init__(self, cfg: GraphPINNConfig) -> None:
        super().__init__()
        self.cfg = cfg
        self.token_embed = nn.Embedding(TOKEN_COUNT, cfg.hidden)
        self.phase_embed = nn.Embedding(2, cfg.hidden)
        self.coord_in = nn.Linear(2, cfg.hidden)
        self.time_in = nn.Linear(4, cfg.hidden)
        self.layers = nn.ModuleList([EdgeBiasedAttention(cfg.hidden, cfg.heads) for _ in range(cfg.layers)])
        self.coord_out = nn.Linear(cfg.hidden, 2)
        self.event_head = nn.Sequential(
            nn.Linear(2 * cfg.hidden + 4, cfg.hidden),
            nn.SiLU(),
            nn.Linear(cfg.hidden, 1),
        )
        self.raw_tau = nn.Parameter(torch.tensor(0.15, dtype=DTYPE))

    def tau(self) -> torch.Tensor:
        return 0.25 + 0.55 * torch.sigmoid(self.raw_tau)

    def forward_phase(self, t: torch.Tensor, phase: str) -> tuple[torch.Tensor, torch.Tensor]:
        bsz = t.shape[0]
        phase_idx = 0 if phase == "H" else 1
        anchors = deformed_anchors(t, self.cfg)
        coords = torch.zeros((bsz, TOKEN_COUNT, 2), dtype=DTYPE, device=t.device)
        coords[:, :ANCHOR_COUNT, :] = anchors
        token_ids = torch.arange(TOKEN_COUNT, device=t.device)
        token_features = self.token_embed(token_ids)[None, :, :].repeat(bsz, 1, 1)
        phase_features = self.phase_embed(torch.full((bsz,), phase_idx, device=t.device))[:, None, :]
        phase_features = phase_features.repeat(1, TOKEN_COUNT, 1)
        time_features = torch.stack(
            [t, t * t, torch.sin(math.pi * t), torch.cos(math.pi * t)], dim=-1
        )
        time_features = self.time_in(time_features)[:, None, :].repeat(1, TOKEN_COUNT, 1)
        x = token_features + phase_features + time_features + self.coord_in(coords)
        bias = topology_bias(phase, t.device)
        for layer in self.layers:
            x = layer(x, bias)
        raw_internal = self.coord_out(x[:, ANCHOR_COUNT:, :])
        # A bounded output prevents unphysical far-field excursions while still
        # allowing the PINN losses to determine the local geometry.
        internal = torch.stack(
            [1.20 * torch.tanh(raw_internal[..., 0]), 0.95 * torch.tanh(raw_internal[..., 1])],
            dim=-1,
        )
        return internal, x[:, ANCHOR_COUNT:, :]

    def event_logit(self, t: torch.Tensor) -> torch.Tensor:
        nodes, h = self.forward_phase(t, "H")
        edge = nodes[:, 1] - nodes[:, 0]
        length = edge.norm(dim=-1, keepdim=True)
        tau = self.tau().expand_as(t[:, None])
        features = torch.cat([h[:, 0], h[:, 1], length, t[:, None], t[:, None] - tau, tau], dim=-1)
        return self.event_head(features).squeeze(-1)


def edge_points(nodes: torch.Tensor, anchors: torch.Tensor, phase: str, edge: tuple[str, int, int]) -> tuple[torch.Tensor, torch.Tensor]:
    kind, i, j = edge
    a = nodes[:, i, :]
    b = anchors[:, j, :] if kind == "anchor" else nodes[:, j, :]
    return a, b


def unit(v: torch.Tensor, eps: float = 1e-8) -> torch.Tensor:
    return v / (v.norm(dim=-1, keepdim=True) + eps)


def plateau_residual(nodes: torch.Tensor, anchors: torch.Tensor, phase: str) -> torch.Tensor:
    node_residuals = [torch.zeros_like(nodes[:, 0, :]) for _ in range(INTERNAL_COUNT)]
    for edge in topology_edges(phase):
        kind, i, _ = edge
        if kind == "anchor":
            a, b = edge_points(nodes, anchors, phase, edge)
            node_residuals[i] = node_residuals[i] + unit(b - a)
        else:
            _, i, j = edge
            edge_vec = nodes[:, j, :] - nodes[:, i, :]
            node_residuals[i] = node_residuals[i] + unit(edge_vec)
            node_residuals[j] = node_residuals[j] - unit(edge_vec)
    residual = torch.stack(node_residuals, dim=1)
    return (residual.square().sum(dim=-1)).mean()


def central_length(nodes: torch.Tensor) -> torch.Tensor:
    return (nodes[:, 1, :] - nodes[:, 0, :]).norm(dim=-1)


def initial_nodes(device: torch.device = DEVICE) -> torch.Tensor:
    # Initial condition from the specified unloaded local dry-foam geometry.
    # This is an IC/BC datum for the PINN, not a trajectory label.
    return torch.tensor([[-0.7804958, 0.0], [-0.2506718, 0.0]], dtype=DTYPE, device=device)


def edge_length_regularization(
    nodes: torch.Tensor,
    anchors: torch.Tensor,
    phase: str,
    t: torch.Tensor,
    tau: torch.Tensor,
    cfg: GraphPINNConfig,
) -> torch.Tensor:
    losses = []
    for edge in topology_edges(phase):
        a, b = edge_points(nodes, anchors, phase, edge)
        length = (b - a).norm(dim=-1)
        if edge[0] == "anchor":
            floor = torch.full_like(length, cfg.min_anchor_length)
        elif phase == "H":
            floor = cfg.t1_threshold + 0.55 * torch.abs(t - tau)
        else:
            floor = cfg.min_new_edge_length + 0.20 * torch.clamp(t - tau, min=0.0)
        losses.append(F.relu(floor - length).square().mean())
    return torch.stack(losses).mean()


def segment_distance(a: torch.Tensor, b: torch.Tensor, p: torch.Tensor) -> torch.Tensor:
    ab = b - a
    denom = (ab * ab).sum(dim=-1).clamp_min(1e-8)
    s = ((p[None, :] - a) * ab).sum(dim=-1) / denom
    s = s.clamp(0.0, 1.0)
    closest = a + s[:, None] * ab
    return (closest - p[None, :]).norm(dim=-1)


def obstacle_loss(nodes: torch.Tensor, anchors: torch.Tensor, phase: str, cfg: GraphPINNConfig) -> torch.Tensor:
    center = torch.tensor(cfg.obstacle_center, dtype=DTYPE, device=nodes.device)
    radius = cfg.obstacle_radius + cfg.film_clearance
    losses = []
    node_dist = (nodes - center[None, None, :]).norm(dim=-1)
    losses.append(F.relu(radius - node_dist).square().mean())
    for edge in topology_edges(phase):
        a, b = edge_points(nodes, anchors, phase, edge)
        losses.append(F.relu(radius - segment_distance(a, b, center)).square().mean())
    return torch.stack(losses).mean()


def midpoint(nodes: torch.Tensor) -> torch.Tensor:
    return 0.5 * (nodes[:, 0, :] + nodes[:, 1, :])


def train(cfg: GraphPINNConfig) -> tuple[GraphT1PINN, list[dict[str, float]]]:
    torch.manual_seed(cfg.seed)
    model = GraphT1PINN(cfg).to(DEVICE)
    opt = torch.optim.AdamW(model.parameters(), lr=cfg.lr, weight_decay=1e-5)
    history: list[dict[str, float]] = []

    for epoch in range(cfg.epochs):
        t = torch.rand((cfg.collocation,), dtype=DTYPE, device=DEVICE)
        tau = model.tau()
        t_h = t[t <= tau.detach()]
        t_v = t[t > tau.detach()]
        if t_h.numel() < 8:
            t_h = torch.linspace(0.0, float(tau.detach()), 32, device=DEVICE)
        if t_v.numel() < 8:
            t_v = torch.linspace(float(tau.detach()), 1.0, 32, device=DEVICE)

        nodes_h, _ = model.forward_phase(t_h, "H")
        anchors_h = deformed_anchors(t_h, cfg)
        nodes_v, _ = model.forward_phase(t_v, "V")
        anchors_v = deformed_anchors(t_v, cfg)

        loss_plateau = plateau_residual(nodes_h, anchors_h, "H") + plateau_residual(nodes_v, anchors_v, "V")
        loss_obstacle = obstacle_loss(nodes_h, anchors_h, "H", cfg) + obstacle_loss(nodes_v, anchors_v, "V", cfg)
        loss_lengths = edge_length_regularization(nodes_h, anchors_h, "H", t_h, tau, cfg)
        loss_lengths = loss_lengths + edge_length_regularization(nodes_v, anchors_v, "V", t_v, tau, cfg)

        tau_batch = tau.reshape(1)
        nodes_h_tau, _ = model.forward_phase(tau_batch, "H")
        nodes_v_tau, _ = model.forward_phase(tau_batch, "V")
        old_len = central_length(nodes_h_tau)
        new_len = central_length(nodes_v_tau)
        loss_t1 = (old_len - cfg.t1_threshold).square().mean()
        loss_t1 = loss_t1 + (midpoint(nodes_h_tau) - midpoint(nodes_v_tau)).square().mean()
        loss_t1 = loss_t1 + F.relu(cfg.t1_threshold - new_len).square().mean()

        t0 = torch.zeros((1,), dtype=DTYPE, device=DEVICE)
        nodes_h0, _ = model.forward_phase(t0, "H")
        loss_initial = (nodes_h0[0] - initial_nodes(DEVICE)).square().mean()

        # Self-supervised event head: event probability should localize near the
        # learnable tau and stay low away from it. This is not a data label; it
        # is a consistency condition linking edge-collapse probability to tau.
        grid = torch.linspace(0.0, 1.0, 96, dtype=DTYPE, device=DEVICE)
        logits = model.event_logit(grid)
        target = torch.exp(-((grid - tau.detach()) / 0.055).square())
        loss_event = F.binary_cross_entropy_with_logits(logits, target)

        # Mild temporal smoothness suppresses unphysical frame-to-frame jumps
        # while leaving the topology switch itself represented by phase change.
        grid_h = torch.linspace(0.0, float(tau.detach()), 48, dtype=DTYPE, device=DEVICE)
        grid_v = torch.linspace(float(tau.detach()), 1.0, 48, dtype=DTYPE, device=DEVICE)
        smooth = torch.tensor(0.0, dtype=DTYPE, device=DEVICE)
        for grid_phase, phase in ((grid_h, "H"), (grid_v, "V")):
            pts, _ = model.forward_phase(grid_phase, phase)
            second = pts[2:] - 2 * pts[1:-1] + pts[:-2]
            smooth = smooth + second.square().mean()

        loss = (
            18.0 * loss_plateau
            + 220.0 * loss_obstacle
            + 35.0 * loss_lengths
            + 120.0 * loss_t1
            + 80.0 * loss_initial
            + 0.25 * loss_event
            + 0.15 * smooth
        )

        opt.zero_grad(set_to_none=True)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
        opt.step()

        if epoch % 50 == 0 or epoch == cfg.epochs - 1:
            history.append(
                {
                    "epoch": float(epoch),
                    "loss": float(loss.detach().cpu()),
                    "plateau": float(loss_plateau.detach().cpu()),
                    "obstacle": float(loss_obstacle.detach().cpu()),
                    "lengths": float(loss_lengths.detach().cpu()),
                    "t1": float(loss_t1.detach().cpu()),
                    "initial": float(loss_initial.detach().cpu()),
                    "event": float(loss_event.detach().cpu()),
                    "smooth": float(smooth.detach().cpu()),
                    "tau": float(tau.detach().cpu()),
                    "old_len_tau": float(old_len.detach().cpu()),
                    "new_len_tau": float(new_len.detach().cpu()),
                }
            )
    return model, history


def evaluate(model: GraphT1PINN, cfg: GraphPINNConfig, frames: int = 140) -> dict[str, np.ndarray]:
    model.eval()
    with torch.no_grad():
        t = torch.linspace(0.0, 1.0, frames, dtype=DTYPE, device=DEVICE)
        tau = float(model.tau().cpu())
        nodes = []
        phases = []
        event_prob = torch.sigmoid(model.event_logit(t)).cpu().numpy()
        plateau = []
        obstacle = []
        length = []
        for ti in t:
            phase = "H" if float(ti.cpu()) <= tau else "V"
            n, _ = model.forward_phase(ti.reshape(1), phase)
            a = deformed_anchors(ti.reshape(1), cfg)
            nodes.append(n[0].cpu().numpy())
            phases.append(phase)
            plateau.append(float(plateau_residual(n, a, phase).cpu()))
            obstacle.append(float(obstacle_loss(n, a, phase, cfg).cpu()))
            length.append(float(central_length(n).cpu()))
    return {
        "t": np.linspace(0.0, 1.0, frames),
        "nodes": np.asarray(nodes),
        "phases": np.asarray(phases),
        "event_prob": event_prob,
        "plateau": np.asarray(plateau),
        "obstacle": np.asarray(obstacle),
        "length": np.asarray(length),
        "tau": np.asarray([tau]),
    }


def anchors_np(t: float, cfg: GraphPINNConfig) -> np.ndarray:
    tt = torch.tensor([t], dtype=DTYPE, device=DEVICE)
    return deformed_anchors(tt, cfg)[0].cpu().numpy()


def draw_state(ax: plt.Axes, t: float, nodes: np.ndarray, phase: str, cfg: GraphPINNConfig, event_prob: float) -> None:
    anchors = anchors_np(t, cfg)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-1.45, 1.10)
    ax.set_ylim(-1.0, 1.0)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.add_patch(
        Circle(cfg.obstacle_center, cfg.obstacle_radius, facecolor="0.78", edgecolor="0.35", lw=1.4)
    )
    ax.add_patch(
        Circle(
            cfg.obstacle_center,
            cfg.obstacle_radius + cfg.film_clearance,
            facecolor="none",
            edgecolor="0.45",
            lw=1.0,
            ls="--",
        )
    )
    for kind, i, j in topology_edges(phase):
        a = nodes[i]
        b = anchors[j] if kind == "anchor" else nodes[j]
        is_central = kind == "node"
        ax.plot([a[0], b[0]], [a[1], b[1]], color="#0057b8" if is_central else "0.28", lw=3 if is_central else 2)
    ax.scatter(anchors[:, 0], anchors[:, 1], s=36, c="0.15", marker="s")
    ax.scatter(nodes[:, 0], nodes[:, 1], s=62, c="#d62728")
    ax.text(
        -1.38,
        0.82,
        f"t {t:.2f}\nphase {phase}\np(T1) {event_prob:.2f}",
        fontsize=9,
        bbox={"boxstyle": "round,pad=0.25", "fc": "white", "ec": "0.85", "alpha": 0.88},
    )


def save_outputs(model: GraphT1PINN, history: list[dict[str, float]], cfg: GraphPINNConfig) -> None:
    outdir = Path(cfg.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    data = evaluate(model, cfg)
    tau = float(data["tau"][0])
    event_idx = int(np.argmin(np.abs(data["t"] - tau)))

    with (outdir / "training_history.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(history[0].keys()))
        writer.writeheader()
        writer.writerows(history)

    with (outdir / "predicted_trajectory.csv").open("w", newline="", encoding="utf-8") as f:
        fieldnames = ["frame", "t", "phase", "event_prob", "central_length", "plateau", "obstacle", "x0", "y0", "x1", "y1"]
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for i, t in enumerate(data["t"]):
            n = data["nodes"][i]
            writer.writerow(
                {
                    "frame": i,
                    "t": float(t),
                    "phase": str(data["phases"][i]),
                    "event_prob": float(data["event_prob"][i]),
                    "central_length": float(data["length"][i]),
                    "plateau": float(data["plateau"][i]),
                    "obstacle": float(data["obstacle"][i]),
                    "x0": float(n[0, 0]),
                    "y0": float(n[0, 1]),
                    "x1": float(n[1, 0]),
                    "y1": float(n[1, 1]),
                }
            )

    picks = [0, max(0, event_idx - 8), event_idx, min(len(data["t"]) - 1, event_idx + 18)]
    fig, axes = plt.subplots(1, 4, figsize=(13.2, 3.8), constrained_layout=True)
    titles = ["initial", "edge collapse", "event region", "post-event"]
    for ax, idx, title in zip(axes, picks, titles):
        draw_state(ax, float(data["t"][idx]), data["nodes"][idx], str(data["phases"][idx]), cfg, float(data["event_prob"][idx]))
        ax.set_title(title, fontsize=10)
    fig.suptitle("Self-supervised physics-informed graph transformer for local T1", fontsize=12)
    fig.savefig(outdir / "graph_pinn_keyframes.png", dpi=220)
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(9.8, 6.0), constrained_layout=True)
    axes[0, 0].plot(data["t"], data["length"], color="#0057b8", lw=2)
    axes[0, 0].axvline(tau, color="#d62728", ls="--")
    axes[0, 0].set_ylabel("central edge length")
    axes[0, 1].plot(data["t"], data["event_prob"], color="#7f5539", lw=2)
    axes[0, 1].axvline(tau, color="#d62728", ls="--")
    axes[0, 1].set_ylabel("edge event probability")
    axes[1, 0].semilogy(data["t"], np.maximum(data["plateau"], 1e-16), color="#9b2226", lw=2)
    axes[1, 0].axvline(tau, color="#d62728", ls="--")
    axes[1, 0].set_ylabel("Plateau residual")
    axes[1, 1].semilogy(data["t"], np.maximum(data["obstacle"], 1e-16), color="#5f6f52", lw=2)
    axes[1, 1].axvline(tau, color="#d62728", ls="--")
    axes[1, 1].set_ylabel("obstacle loss")
    for ax in axes.flat:
        ax.set_xlabel("t")
        ax.grid(alpha=0.22)
    fig.suptitle(f"Graph-PINN diagnostics, learned tau = {tau:.4f}", fontsize=12)
    fig.savefig(outdir / "graph_pinn_diagnostics.png", dpi=220)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.8, 4.5), constrained_layout=True)

    def update(i: int) -> Iterable[plt.Artist]:
        ax.clear()
        draw_state(ax, float(data["t"][i]), data["nodes"][i], str(data["phases"][i]), cfg, float(data["event_prob"][i]))
        return ax.artists

    from matplotlib.animation import FuncAnimation

    ani = FuncAnimation(fig, update, frames=len(data["t"]), interval=60, blit=False)
    ani.save(outdir / "graph_pinn_animation.gif", writer=PillowWriter(fps=18))
    plt.close(fig)

    notes = f"""# Physics-Informed Graph T1 Model

This run is not trained on a synthetic trajectory. The graph transformer predicts
Plateau-vertex positions and an edge-collapse probability from time, topology,
boundary anchors, and graph attention. The losses are self-supervised:

```text
L = L_plateau + L_obstacle + L_T1 + L_event_consistency + L_smooth
```

The T1 event is discrete at evaluation time: topology H is used before the
learned event time and topology V after it. The network is not forced to make
the new edge perpendicular to the old one. The new geometry is constrained by
midpoint continuity, old-edge collapse, positive new-edge length, obstacle
non-penetration, and Plateau force balance.

Learned event time tau: {tau:.6f}
Final training row: {history[-1]}

This is still a local ideal dry-foam model. It becomes an experimental
simulation only after replacing/validating the image-free losses with measured
foam graph sequences from microscopy frames.
"""
    (outdir / "MODEL_NOTES.md").write_text(notes, encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epochs", type=int, default=GraphPINNConfig.epochs)
    parser.add_argument("--outdir", default=GraphPINNConfig.outdir)
    args = parser.parse_args()

    cfg = GraphPINNConfig(epochs=args.epochs, outdir=args.outdir)
    model, history = train(cfg)
    save_outputs(model, history, cfg)
    print(f"device: {DEVICE}")
    print(f"saved outputs in {cfg.outdir}")
    print(f"final: {history[-1]}")


if __name__ == "__main__":
    main()
