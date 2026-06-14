# PFTA-DiT: Phase-Field Thermodynamic Attention Diffusion Transformer

## 1. Motivation

The original PFTA-PINN used a UNet backbone. UNet has two structural problems for our use case:

1. **K hardcoded in every conv layer**: `Conv2d(K·C, ..., ...)` appears at every scale. Changing K requires rebuilding the entire network. Bubble add/delete is impossible.
2. **Local receptive field**: UNet early layers see only 3×3 neighborhoods. T1 topology changes and coalescence are non-local events (two distant bubbles interact). UNet compensates with multiple attention bolted on afterward — PFTA Layer + BubbleCrossAttention + BubbleSelfAttention — which is inelegant.

DiT (Peebles & Xie 2022) solves both: **K only enters in the input projection; all subsequent layers are K-agnostic, and global attention captures long-range bubble interaction from layer one.**

Modern SOTA diffusion models (SD3, FLUX, PixArt-α, SiT) all use DiT backbones. UNet is effectively deprecated in this space.

---

## 2. Architecture

```
Input: φ_t ∈ ℝ^{K×H×W},  states ∈ ℝ^{N×5},  t,  σ_GG/σ_LG,  β̃

① PatchEmbed:  φ (K×H×W) → patch tokens (Np × d)
   K only appears here. Subsequent layers see only d-dim tokens.
   2D sincos positional embedding added.

② BubbleEmbed: states (N×5) → bubble tokens (N × d)
   states = [x̄/W, ȳ/H, R̄/W, q_nw, active_flag]
   Inactive bubble: all-zeros → near-zero token (dynamic add/delete)

③ Condition:   t + σ_GG/σ_LG + β̃ → c ∈ ℝ^d
   Each via SinusoidalEmbedder or MLP, summed.

④ Tokens:  [patch tokens (Np); bubble tokens (N)]  →  (Np+N) × d

⑤ L × DiTBlock:
   - adaLN-Zero conditioning on c (scale/shift/gate, zero-init)
   - Self-attention over all tokens: patch↔patch, patch↔bubble, bubble↔bubble
   - GELU FFN

⑥ Unpatch:  patch tokens → FinalLayer(adaLN) → (B, Np, max_K·p²) → (B, max_K, H, W)
   Take first K channels: v̂_α (K×H×W)

⑦ Zero-sum:  v_α = v̂_α − mean_α(v̂_α)
   Ensures Σ_α v_α = 0 → Σ_α φ_α is conserved by the Euler step.

⑧ Rollout:  φ_{t+1} = softmax(φ_t + dt·v_α,  dim=α)
   softmax maps to [0,1] and sums to 1 — hard Σφ_α=1 constraint at every pixel.
```

---

## 3. Why This Works for Our Four Phenomena

| Phenomenon | Mechanism in PFTA-DiT |
|---|---|
| Contact angle | σ_GG/σ_LG via adaLN conditioning; equilibrium angle encoded in L_AC residual |
| Coalescence | Patch↔bubble attention sees when two bubble regions overlap; L_energy drives merging |
| Splitting | Same attention detects neck thinning; AC double-well drives separation |
| T1 transition | Global attention captures four-bubble neighbor rearrangement from the first block |

---

## 4. K-agnosticism and Dynamic Bubbles

`max_K` is a model capacity parameter (e.g., 7 for up to 6 bubbles + liquid).  
`K` at inference can be any value ≤ `max_K`:

- **Train**: K=3 (2 bubbles + liquid). Unused channels zero-padded in PatchEmbed.
- **Inference N bubbles**: K=N+1, zero-pad to max_K in PatchEmbed.
- **Add bubble**: Append new bubble state to states tensor, set active_flag=1.
- **Remove bubble**: Set active_flag=0 → token → 0 → invisible to attention.

No UNet conv weights change. The only layer that touches K is `PatchEmbed.proj`.

---

## 5. Physical RoPE (Level 1)

In the original PFTA layer, the attention logit between spatial position x and phase α was:

```
logit_α(x) = β · q(x)ᵀ h_α(x) − σ_α κ_α / η
```

where `h_α(x) = [∇²φ_α(x), f'(φ_α)/η², φ_α(x), ∂_x φ_α, ∂_y φ_α]` — a function of `(x − x̄_α)`.

In PFTA-DiT, this structure is **implicit**: the patch token at position x already encodes `φ_α(x)` and its neighborhood (via patch structure + positional embedding). The bubble token encodes `x̄_α`. Their interaction through self-attention naturally captures the Physical RoPE relationship without an explicit formula.

**Level 2 (bubble↔bubble)**: The bubble token carries `(x̄_α, ȳ_α)` in its features. The attention between bubble tokens approximates the Young equation for inter-bubble forces. Explicit 2D RoPE on centroid coordinates is optional enhancement.

---

## 6. Anti-Collapse

The trivial solution φ_α = 1/K is **suppressed structurally** in PFTA-DiT:

1. Every rollout starts from a structured φ_IC (two tanh bubbles), never from the trivial field.
2. `softmax(φ_t + dt·v_α)` at each step: the softmax output equals 1/K only if all logits are equal, which requires `v_α` to be perfectly constant across channels — the network has no incentive to produce this.
3. `L_AC = ||τ·v_α + δF/δφ_α − λ||²` is small when the model matches Allen-Cahn dynamics, which are non-trivial near bubble interfaces.

If collapse is detected (channel mean std < 0.02), add `L_IC = W_IC · ||φ_IC_recon − φ_IC||²` with W_IC=500.

---

## 7. Loss Functions

```
L = w_AC · L_AC + w_E · L_energy

L_AC     = ||τ v_α + δF/δφ_α − λ||²        Allen-Cahn PDE residual
L_energy = ReLU(F(φ_{t+1}) − F(φ_t))       Thermodynamic monotonicity
```

NTK adaptive weights balance `L_AC` and `L_energy` (optional).  
No FD data. Pure PINN.

---

## 8. Configurations

| Mode   | Grid    | patch_size | d_model | n_layers | Params  | GPU     |
|--------|---------|-----------|---------|----------|---------|---------|
| tiny   | 64×64   | 8 → 64p   | 64      | 4        | ~400K   | <0.3GB  |
| small  | 128×128 | 8 → 256p  | 128     | 6        | ~2M     | ~1GB    |
| full   | 256×256 | 16 → 256p | 256     | 8        | ~8M     | ~3GB    |

Compared to the old UNet (1.3M params for tiny at 64×64), PFTA-DiT tiny is **3× smaller** and uses **global attention from layer 1**.

---

## 9. Training Protocol

```bash
# Smoke test (100 steps, check no collapse, check loss decreases)
python pfta_dit_train.py --train --tiny --steps 100

# Mechanism check (1000 steps, verify contact angle + coalescence structure)
python pfta_dit_train.py --train --tiny --steps 1000

# Full mechanism (5000 steps)
python pfta_dit_train.py --train --tiny --steps 5000
```

Numerical precision is NOT the goal at this stage. Qualitative correctness:
- φ channels remain structured (not 1/K uniform)
- L_AC decreases monotonically
- Different σ_GG values produce different equilibrium angles
