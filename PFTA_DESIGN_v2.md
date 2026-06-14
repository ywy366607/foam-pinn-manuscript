# Phase-Field Thermodynamic Attention (PFTA-PINN) — 设计文档 v2

---

## 核心命题

将 Transformer attention 的任意 Hopfield 能量替换为 MPF 物理自由能，推导出
**Phase-Field Thermodynamic Attention（PFTA）**。

$$\boxed{\phi_\alpha^{(l+1)}(x,t) = \text{softmax}_\alpha\!\left(\beta\, q(x,t)^\top h_\alpha(x) - \frac{\sigma_\alpha(x)\,\kappa_\alpha(x)}{\eta}\right)}$$

softmax 归一化结构性满足 $\sum_\alpha \phi_\alpha = 1$，Lagrange 乘子 λ 从表示中消失。

---

## 一、PFTA-PINN 非他不可的理由

> 这是全文最重要的一节。必须回答：有了 FD 仿真器，为什么还要 PINN？

### 1.1 FD 仿真器能做什么，不能做什么

FD 仿真器（`run_coalescence.py`）是一个**正向求解器**：给定初始条件和物理参数 $(σ_{αβ}, η, \rho, \mu)$，输出 $\phi(x,t)$ 轨迹。

它有三个根本局限：

| 局限 | 具体表现 |
|------|---------|
| **只能正向** | 不能从观测推断参数；想知道某段泡沫的 σ_GG/σ_LG，必须手动扫描参数空间 |
| **每次重跑** | 换一组 (σ_αβ, β̃) 就要重跑几小时；无法在参数空间里连续插值 |
| **N 固定** | N=4 的泡沫需要重新设置，不能从 N=2 的知识直接迁移 |

**结论**：FD 仿真器是本文的物理验证工具，不是 PINN 的竞争对手。
PFTA-PINN 的训练完全不依赖 FD 数据——它直接从方程出发。

---

### 1.2 PFTA-PINN 的三个"非他不可"

#### ① 参数反演（最强论点）

**FD 做不到**：给定一段实验观测的泡沫演化 $\phi_\text{obs}(x, t_0 \ldots t_1)$，无法直接推断 $\sigma_{GG}/\sigma_{LG}$。FD 只能穷举——扫描参数空间，看哪个跑出来的结果最接近观测，代价是 $O(N_\text{grid}^2)$ 次仿真。

**PFTA 能做到**：
```
观测 φ_obs(x, t₀...t₁)
        ↓
PFTA forward: φ(σ_αβ, β̃) → φ_pred(x,t)
        ↓ 梯度回传（∂L/∂σ_αβ）
推断 σ_GG/σ_LG        ← 一次梯度下降，而不是参数扫描
```

原理：PFTA 训练时将 $(σ_{αβ}, \tilde\beta)$ 作为**条件输入**嵌入网络。训练完成后，固定网络权重，把 $\sigma_{αβ}$ 变成可优化变量，通过最小化 $\|\phi_\text{pred} - \phi_\text{obs}\|^2$ 直接反演。

**论文实验**：给定 FD 仿真器在未知 σ 下生成的轨迹（充当"实验观测"），用 PFTA 反演出 σ，比较误差。这是 FD 根本做不到的定量验证。

---

#### ② 连续参数空间——β̃-σ 相图（核心论断）

**FD 做什么**：想画一张 $(\tilde\beta, \sigma_{GG}/\sigma_{LG})$ 相图，需要在网格上跑 $N_\beta \times N_\sigma$ 次完整仿真。$50 \times 50$ 的网格 = 2500 次仿真，不可行。

**PFTA 能做什么**：训练一次，在参数空间里连续插值。$(\tilde\beta, \sigma_{αβ})$ 是条件嵌入，推理时一次 forward pass 就能扫描整个相图。

相图的四个区域：融合（S>0）/ 稳定接触（θ=120°）/ 排斥（θ=0°）/ T1 重排——全部由同一个 β̃ 控制，这是 PFTA 架构本身的理论贡献。

**论文实验**：展示 PFTA 输出的 β̃-σ 相图（连续曲面），对比 FD 在少数离散点的验证值。相图边界对应不同拓扑事件的触发阈值，是全文的 Hero Figure。

---

#### ③ N-agnostic 泡沫泛化

**FD 做什么**：N=2 和 N=10 是完全不同的仿真，不共享任何信息。

**PFTA 能做什么**：相对几何编码（类比 RoPE）——attention 权重只依赖气泡间的**相对**位置和表面张力，不依赖气泡的绝对身份或数量。训练 N=2，推理 N=10 时，新气泡自动参与 attention 计算，无需重训。

**论文实验**：训练集 N=2，测试集 N=4, 6, 8, 12——画出相场误差 vs N 曲线，验证泛化能力。

---

### 1.3 PFTA 架构本身的理论贡献

即使不做反演、不做泛化，PFTA 的**推导**本身也是贡献：

> 将 MPF 空间平衡条件 $\delta\mathcal{F}/\delta\phi_\alpha = \lambda$ 改写为 Boltzmann 不动点，并证明其与 Transformer attention 在 $O(\eta)$ 精度内等价。

这给出了一个有物理含义的 attention：

- logit 不是任意内积，而是**曲率压力 + 界面能**的组合
- attention 温度不是超参数，而是**无量纲热力学温度 β̃**
- 多层堆叠不是特征变换，而是**平衡态迭代细化**
- softmax 归一化不是数值技巧，而是**归一化约束 $\sum\phi_\alpha=1$ 的结构性满足**

任何其他 attention 变体都没有这种逐项的物理对应。

---

## 二、FD 仿真器的正确定位

**FD 仿真器不是 PINN 的训练数据来源，是论文的物理框架验证工具。**

```
论文逻辑：

第3节  FD 仿真器
  └─ 证明物理方程正确：θ=120° / 融合 / 排斥 均复现 Vakili 2020 Fig.2
  └─ 这是"我们的方程是对的"的证明，不是训练数据

第4节  PFTA-PINN（纯方程驱动，零 FD 数据）
  └─ 从 L_PDE + L_energy + L_IC 出发，直接学习相场动力学
  └─ FD 仅用于最终定量对标（误差曲线、接触角精度）

第5节  PFTA 独有能力（FD 做不到）
  └─ ① 参数反演
  └─ ② β̃-σ 相图（连续参数空间）
  └─ ③ N-agnostic 泛化
```

---

## 三、物理方程

### 3.1 多相场 Allen-Cahn

气泡 α=1,...,N，液相 α=0，归一化约束 $\sum_\alpha \phi_\alpha = 1$：

$$\tau \partial_t \phi_\alpha = -\frac{\delta \mathcal{F}}{\delta \phi_\alpha} + \lambda, \qquad \lambda = \frac{1}{N+1}\sum_\gamma \frac{\delta \mathcal{F}}{\delta \phi_\gamma}$$

自由能泛函（Steinbach MPF）：

$$\mathcal{F}[\{\phi_\alpha\}] = \int_\Omega \sum_{\alpha < \beta} \sigma_{\alpha\beta} \left[\frac{\eta^2}{2}\nabla\phi_\alpha \cdot \nabla\phi_\beta + \frac{1}{\eta^2}\phi_\alpha^2 \phi_\beta^2 \right] dV$$

σ_αβ 是唯一物理控制参数：

| σ_GG/σ_LG | 物理行为 |
|-----------|---------|
| 0.5（<1） | θ=120°，稳定接触 |
| >2（S>0） | 融合 |
| =2（θ=0°）| 排斥 |

### 3.2 NS 耦合（全程统一，不分阶段）

$$\rho(\partial_t u + u \cdot \nabla u) = -\nabla p + \mu \nabla^2 u + \underbrace{\sum_\alpha \frac{\delta \mathcal{F}}{\delta \phi_\alpha} \nabla \phi_\alpha}_{f_\text{cap}}$$
$$\nabla \cdot u = 0$$

**NS 从第 0 步始终耦合，不在融合后才"开启"。** 行为差异来自 $f_\text{cap}$ 的各向异性程度：

| 拓扑状态 | $f_\text{cap}$ 分布 | NS 流速 |
|----------|---------------------|---------|
| 稳定圆形泡 | 周向均匀，合力≈0 | ≈ 0，NS 在线但静默 |
| 融合花生颈 | 颈部曲率极大，各向异性强 | **强内流**，驱动圆化 |
| T1 过渡态 | 四泡顶点不对称 | 中等流速，加速重排 |
| 分裂颈缩 | 颈部压力梯度 | **重要**，加速断裂 |

**统一意义**：同一套 MPF-AC+NS 方程，同一个 $\sigma_{\alpha\beta}$ 参数，四类拓扑事件自然涌现。PINN 不需要区分"哪个阶段开 NS"。

**PINN 的优势**：autograd 计算的 $\nabla\phi$ 比 FD 的 $O(\Delta x)$ 中心差分更平滑，毛细力 $f_\text{cap}$ 更精确，界面轮廓更干净。

### 3.3 接触角的变分起源

三相交汇处稳态条件自动给出 Young 方程：

$$\cos\frac{\theta}{2} = \frac{\sigma_{GG}}{2\sigma_{LG}}$$

无需额外边界条件，误差 O(η)。

---

## 四、PFTA 推导

### 4.1 Hopfield 网络与 Attention（Ramsauer 2020）

标准 Hopfield 能量：$E = -\frac{1}{\beta}\text{lse}(\beta, X^\top \xi) + \frac{1}{2}\|\xi\|^2$

不动点更新：$\xi^\text{new} = X\,\text{softmax}(\beta X^\top \xi)$ — 等价于 Transformer attention。

**关键观察**：logit $x_\alpha^\top \xi$ 是**任意**内积，无物理含义。MPF 系统存在真实物理能量可以替换它。

### 4.2 五步推导

**步骤①** MPF 空间平衡：$\mu_\alpha \equiv \delta\mathcal{F}/\delta\phi_\alpha = \lambda$

**步骤②** 改写为 Boltzmann 不动点：

$$\phi_\alpha^* = \frac{\exp(-\beta\,\mu_\alpha[\{\phi^*\}])}{\sum_\gamma \exp(-\beta\,\mu_\gamma[\{\phi^*\}])}$$

**步骤③** 分解 μ_α：

$$\kappa_\alpha = -\nabla^2\phi_\alpha + f'(\phi_\alpha)/\eta^2 \quad \text{（局部曲率）}$$
$$\sigma_\alpha = \sum_{\beta\neq\alpha}\sigma_{\alpha\beta}\phi_\beta \quad \text{（有效界面能）}$$
$$h_\alpha(x,t) = [\nabla^2\phi_\alpha,\; f'(\phi_\alpha)/\eta^2,\; \phi_\alpha,\; \nabla\phi_\alpha] \in \mathbb{R}^{d_h}$$
$$q(x,t) = \text{MLP}_\theta(x,t) \in \mathbb{R}^{d_h} \quad \text{（可学习空间查询）}$$

近似分解（误差为可学习残差）：
$$-\mu_\alpha \approx q^\top h_\alpha - \frac{\sigma_\alpha \kappa_\alpha}{\eta}$$

**步骤④** PFTA 更新规则：

$$\phi_\alpha^{(l+1)}(x,t) = \text{softmax}_\alpha\!\left(\beta\, q^\top h_\alpha - \frac{\sigma_\alpha \kappa_\alpha}{\eta}\right)\Bigg|_{\phi=\phi^{(l)}}$$

**步骤⑤** 封闭能量函数：

$$E_\text{PFTA} = -\frac{1}{\beta}\,\text{lse}\!\left(\beta,\left\{q^\top h_\alpha - \frac{\sigma_\alpha \kappa_\alpha}{\eta}\right\}_\alpha\right) + \frac{1}{2}\|q\|^2$$

与 Hopfield 唯一区别：logit 中的热力学惩罚项 $-\sigma_\alpha\kappa_\alpha/\eta$，直接来自物理。

### 4.3 无量纲温度 β̃（统一序参量）

$$\tilde\beta \equiv \frac{\beta\sigma_0}{\eta}, \qquad \sigma_0 = \min_{\alpha\neq\beta}\sigma_{\alpha\beta}$$

| β̃ 范围 | 物理状态 |
|---------|---------|
| β̃ ≪ 1 | 界面弥散，扩散极限 |
| β̃ ≫ 1 | 界面锐利，sharp interface 极限 |
| β̃ = β̃_merge | 融合触发阈值 |
| β̃ = β̃_T1 | T1 重排触发阈值 |
| β̃ = β̃_split | 分裂触发阈值 |

四类拓扑事件统一由同一个 β̃ 控制——这是"非他不可"的理论核心。

---

## 五、完整网络架构

### 5.1 总体流程

```
初始条件 φ₀(x)  +  条件参数 (σ_αβ, β̃)
                ↓
         FNO-Encoder
         φ(256², K) → z(32², C)
                ↓
         Bubble Tokenizer
         z → {b₁,...,b_N}  (质心、半径、压力)
                ↓
    ┌──── PFTA Layer × L ────┐
    │  空间 token:            │
    │  logit = βq⊤h - σκ/η  │  ← 物理 attention
    │                         │
    │  bubble token:          │
    │  soft gating s_α        │  ← 拓扑事件
    └─────────────────────────┘
                ↓
    z_next = z + dt · v_θ(z, [σ_αβ, β̃], t)
                ↓
         FNO-Decoder
         z_next → φ'(256², K)
```

**条件参数 $(σ_{αβ}, \tilde\beta)$ 的嵌入方式**：

```python
cond = MLP([sigma_GG, sigma_LG, beta_tilde])  # → R^d
# 注入到每个 PFTA Layer 的 q(x,t) 计算中
q(x,t) = MLP_theta(x, t, cond)
```

这是参数反演和连续相图的基础——训练时 $(σ_{αβ}, \tilde\beta)$ 是输入，推理时可以优化它们。

### 5.2 两级 Token 详细说明

**级别 1：空间-气泡 cross-attention（PFTA Layer）**

每个空间位置 $x_i$ 作为查询，每个气泡 $\alpha$ 作为键值，执行 PFTA 更新：

$$\phi_\alpha^{(l+1)}(x_i) = \text{softmax}_\alpha\!\left(\beta\,q(x_i)^\top h_\alpha(x_i) - \frac{\sigma_\alpha(x_i)\kappa_\alpha(x_i)}{\eta}\right)$$

计算流程：
1. FD 计算 $\nabla\phi_\alpha$, $\nabla^2\phi_\alpha$（AC 方程已需要，stop-gradient）
2. $h_\alpha(x_i) = [\nabla^2\phi_\alpha,\; f'(\phi_\alpha)/\eta^2,\; \phi_\alpha,\; \partial_x\phi_\alpha,\; \partial_y\phi_\alpha] \in \mathbb{R}^5$
3. $q(x_i,t) = \text{MLP}_\theta(x_i, t, \sigma_{GG}/\sigma_{LG}, \tilde\beta) \in \mathbb{R}^5$
4. logit → softmax over $\alpha$ → $\phi^{(l+1)}(x_i)$

**Physical RoPE（Level 1 位置编码的理论地位）**

标准 RoPE 对 1D 序列：$\text{logit}(m,n) = q_m \cdot (R_{m-n} k_n)$，只依赖相对位置 $m-n$。

PFTA Level 1 中，$h_\alpha(x_i)$ 对球形气泡（圆心 $x_\alpha$，半径 $R_\alpha$）有：

$$\phi_\alpha(x_i) \approx \tfrac{1}{2}\!\left(1-\tanh\tfrac{2(|x_i-x_\alpha|-R_\alpha)}{\eta}\right), \quad
\nabla\phi_\alpha(x_i) \propto -\tfrac{x_i - x_\alpha}{|x_i-x_\alpha|}$$

因此 $h_\alpha(x_i)$ 是 **相对位置** $(x_i - x_\alpha)$ 和 $R_\alpha$ 的函数，天然满足 translation equivariance：

$$\text{logit}_\alpha(x_i) = \beta\,q(x_i)^\top \underbrace{\mathcal{K}(x_i-x_\alpha, R_\alpha)}_{\text{物理空间核}} - \underbrace{\mathcal{C}(x_i-x_\alpha, R_\alpha)}_{\text{曲率惩罚}}$$

| | RoPE（语言模型） | PFTA Physical RoPE（本文） |
|--|----------------|--------------------------|
| 位置核 | $R_{\Delta m}$（旋转矩阵） | $\mathcal{K}(x_i-x_\alpha, R_\alpha)$（MPF 界面核） |
| 编码信息 | 相对距离（标量） | 距离 + 方向 + 曲率（向量场） |
| 适应性 | 固定 | 随相场演化动态更新 |
| 来源 | 几何（正弦） | 物理（MPF 自由能推导） |

**结论**：Level 1 无需额外加 2D RoPE，$h_\alpha(x_i)$ 本身即是物理推导的自适应空间核。

---

**级别 2：气泡-气泡 self-attention（含 2D RoPE）**

N 个气泡 token 之间建模相互作用（谁会融合、谁会发生 T1）。

- $b_\alpha = \text{MLP}(\bar{x}_\alpha/W,\; \bar{y}_\alpha/H,\; \bar{R}_\alpha/W,\; \sigma_{\alpha\cdot},\; p_\alpha) \in \mathbb{R}^D$
- **为什么需要显式 2D RoPE**：bubble token $b_\alpha$ 的 attention logit $q_\alpha \cdot k_\beta$ 本身不知道两个气泡的相对位置，需要显式注入

$$\text{logit}_{\alpha\beta} = (R^{2D}_{x_\alpha, y_\alpha}\, q_\alpha) \cdot (R^{2D}_{x_\beta, y_\beta}\, k_\beta) = q_\alpha \cdot R^{2D}_{\Delta x, \Delta y}\, k_\beta$$

  其中 $R^{2D}$ 对 $D/2$ 维对分别旋转 x 和 y 分量，只依赖相对质心距 $(\bar{x}_\alpha-\bar{x}_\beta,\;\bar{y}_\alpha-\bar{y}_\beta)$。

- 输出：每个气泡得到上下文感知的 token $\tilde{b}_\alpha \in \mathbb{R}^D$
- Soft gating：$s_\alpha = \sigma(g_\theta(\tilde{b}_\alpha)) \in (0,1)$，控制 token 生死

### 5.3 拓扑事件的软性处理（保持梯度连续）

**融合（N → N-1）**：
- 触发信号：液膜区域 logit_liq < logit_gas（液相在膜区变为能量不稳定态）
- 执行：$s_\beta = \sigma(\text{logit\_liq}(x_\text{film}))$，连续从 1 降到 0
- **全程可微**，不断梯度

**分裂（N → N+1）**：
- 触发信号：$\phi_\alpha$ 出现双峰（颈部曲率 $\delta^2\mathcal{F}/\delta\phi_\alpha^2 < 0$）
- 执行：高斯包络平滑初始化 $\phi_{N+1}$，加入 softmax
- **全程可微**

**T1 重排（N 不变）**：
- 完全连续，PFTA 能量景观自动处理，**零离散操作**
- 四泡顶点 logit 势均力敌（Hopfield 元稳态）→ 鞍点跨越 → 自发重排

### 5.4 FNO 编解码器规格

```
Encoder: φ(256², K+1) → z(32², C)
  3× FNO block（modes=16, width=64），下采样 8×

Decoder: z(32², C) → φ'(256², K+1)
  3× FNO block（modes=16, width=64），上采样 8×
  输出经 project_sum_constraint 归一化
```

---

## 六、损失函数（纯方程驱动）

$$\mathcal{L} = w_1 \mathcal{L}_\text{AC} + w_2 \mathcal{L}_\text{NS} + w_3 \mathcal{L}_\text{energy} + w_4 \mathcal{L}_\text{IC}$$

**没有 $\mathcal{L}_\text{data}$。** PFTA-PINN 完全从方程出发，不依赖 FD 数据。
NS 残差覆盖**全轨迹**，不区分融合前后。权重由 NTK 自适应调节。

### 6.1 AC 残差损失

$$\mathcal{L}_\text{AC} = \frac{1}{|\mathcal{S}|}\sum_{(x,t)\in\mathcal{S}}\sum_\alpha \left\|\tau\partial_t\phi_\alpha + \frac{\delta\mathcal{F}}{\delta\phi_\alpha} - \frac{1}{N+1}\sum_\gamma\frac{\delta\mathcal{F}}{\delta\phi_\gamma}\right\|^2$$

拓扑事件时间窗口内，用 $|\dot{\mathcal{F}}|$ 自动加密时间配点（GAR 变体）。

### 6.2 NS 残差损失（全轨迹）

$$\mathcal{L}_\text{NS} = \frac{1}{|\mathcal{S}|}\sum_{(x,t)\in\mathcal{S}} \left\|\rho(\partial_t u + u\cdot\nabla u) + \nabla p - \mu\nabla^2 u - f_\text{cap}\right\|^2 + \left\|\nabla\cdot u\right\|^2$$

其中 $f_\text{cap} = \sum_\alpha \frac{\delta\mathcal{F}}{\delta\phi_\alpha}\nabla\phi_\alpha$。

**全轨迹统一施加**：无论泡沫处于哪个拓扑阶段，NS 方程始终成立。
对于圆形泡沫，$f_\text{cap}$ 各向同性，NS 残差自动趋零，不引入额外约束。

### 6.3 热力学单调性损失

$$\mathcal{L}_\text{energy} = \frac{1}{|\mathcal{T}|}\sum_{t_i < t_j} \text{ReLU}\!\left(\mathcal{F}[\phi(t_j)] - \mathcal{F}[\phi(t_i)]\right)$$

编码热力学第二定律，保证拓扑事件不可逆。

### 6.4 初始条件损失

$$\mathcal{L}_\text{IC} = \sum_\alpha \|\phi_\alpha(\cdot, 0) - \phi_\alpha^0\|^2 + \|u(\cdot, 0)\|^2$$

速度场初始条件为静止（$u_0 = 0$），物理上正确。

---

## 七、工程实现要点

### 7.1 Stop-gradient（自洽迭代的梯度处理）

PFTA 不动点迭代中，$h_\alpha$ 依赖 $\phi$，若完全展开计算图会产生高阶导数。

```python
h_alpha = compute_features(phi.detach())   # stop-grad：梯度不通过 φ 回传
logit = beta * (q @ h_alpha) - sigma_alpha * kappa_alpha / eta
phi_next = softmax(logit)                  # 梯度只通过 q(x,t) 和 σ_αβ 回传
```

已在 `pfm_ar_train.py` 的 stop-grad rollout 中实现，直接继承。

### 7.2 无四阶导数

v1 文档提到 CH 方程需要 ∇⁴φ 的问题——**我们用 AC，不用 CH**，最高只需 ∇²φ，已在 `functional_derivative()` 中计算，无此问题。

### 7.3 参数反演的实现

```python
# 训练阶段：σ_αβ 是条件输入
model = PFTAModel(...)
train(model, loss=L_PDE + L_energy + L_IC, cond=(sigma_GG, sigma_LG, beta_tilde))

# 反演阶段：固定模型权重，σ_αβ 变成可优化变量
sigma_inv = nn.Parameter(torch.tensor([1.5]))  # 初始猜测
optimizer = Adam([sigma_inv], lr=1e-3)
for step in range(1000):
    phi_pred = model(phi0, cond=(sigma_inv, sigma_LG, beta_tilde))
    loss = ||phi_pred - phi_obs||²
    loss.backward()    # ∂loss/∂sigma_inv 通过 model 回传
    optimizer.step()
```

### 7.4 GPU 利用率

FD 仿真器因 autograd 串行，GPU 利用率 <20%。PFTA 用 FNO conv2d，GPU 利用率 >60%——这本身也是实用价值之一。

---

## 八、实验设计

所有实验均为**纯 PINN 输出**，FD 仅用于最终对标，不参与训练。

### 实验 1：接触角基准

- 扫描 σ_GG/σ_LG ∈ [0.5, 2.0]，比较 PFTA 输出的 θ 与 Young 方程理论值
- 验证 O(η) 误差界（附录命题 8.1）
- FD 对标：少数离散点验证数值

### 实验 2：融合动力学

- PFTA 输出颈部半径 r(t) 曲线
- **关键图**：融合前后 logit_liq 分布——可视化触发条件内化为能量景观的核心论断
- FD 对标：r(t) 曲线定量误差

### 实验 3：T1 重排（核心实验）

- 4 气泡初始构型，PFTA 自发产生 T1 重排（无离散操作）
- **关键图**：T1 时刻 PFTA 能量景观截面，标注鞍点
- FD 对标：T1 时刻误差 <5%，界面 Hausdorff 距离

### 实验 4：分裂

- 长椭圆气泡，PFTA 输出 φ_α 双峰涌现过程
- **关键图**：logit_α 双极小出现时刻（分裂触发信号可视化）

### 实验 5：β̃-σ 相图（Hero Figure）

- 扫描 (β̃, σ_GG/σ_LG)，一次训练，连续 forward pass 覆盖整个参数空间
- 输出：四区域相图（融合 / 接触角 / T1 / 稳定泡沫）
- FD 对标：少数离散点（FD 无法做整个相图，这正是优势所在）

### 实验 6：参数反演（独有能力验证）

- 用 FD 在不同未知 σ 下生成"伪观测"轨迹
- PFTA 从轨迹反演 σ_GG/σ_LG，比较误差
- 这是 FD 根本做不到的，是"非他不可"的直接实验证明

### 实验 7：N-agnostic 泛化

- 训练 N=2，测试 N=4, 6, 8, 12
- 画相场误差 vs N 曲线

---

## 九、理论分析

### 9.1 softmax 替换 λ 的 O(η) 误差界

softmax 归一化与投影梯度流一阶条件等价性，误差来自界面弯曲高阶项，约 1.5 页证明。

### 9.2 PFTA 迭代压缩映射（收敛性）

**命题**：β̃ < β̃_c 时，PFTA 是压缩映射，收缩系数 ρ = O(β̃)。

### 9.3 T1 鞍点存在性

**命题**：Δσ = σ_AB - σ_AN - σ_BN < 0 时，四泡顶点邻域内存在鞍点，高度 O(|Δσ|/η)；Δσ > 0 时鞍点消失，T1 不发生。

### 9.4 Sharp interface 极限

**命题**：β̃ → ∞ 时，PFTA 稳态收敛到 sharp interface 解，误差 O(1/β̃)。

---

## 十、与传统方法对比

| | 传统 MPF（FD） | MLP PINN | **PFTA（本文）** |
|--|--------------|----------|-----------------|
| 求解方式 | 有限差分 | 点式 MLP | 物理 attention 迭代 |
| 气泡数 N | 固定 | 固定 | 动态，软性增删 |
| 融合触发 | 启发式规则 | 不支持 | 自由能景观内化 |
| 分裂触发 | 手动 | 不支持 | 曲率双峰涌现 |
| T1 重排 | 拓扑手术 | 不支持 | 鞍点跨越，零操作 |
| **参数反演** | ❌ 需参数扫描 | ❌ | **✅ 梯度反传** |
| **连续参数空间** | ❌ 每次重跑 | ❌ | **✅ 条件嵌入** |
| **N 泛化** | ❌ 重新建模 | ❌ | **✅ 相对几何编码** |
| GPU 利用率 | <5% | <20% | >60%（FNO） |

---

## 十一、代码文件映射

```
D:\PINN\phase\
├── mpf_physics.py         # MPF 自由能、AC 演化
├── mpf_ns.py              # NS 耦合（Chorin + FFT + 隐式粘性）
├── run_coalescence.py     # FD 仿真器（论文第3节：物理验证）
│     └── outputs/coalescence/
│           ├── coalescence_dynamics.png
│           └── coalescence_animation.gif
│
├── pfm_ar_train.py        # 现有 AR PINN
│                          # 继承：NTK、stop-grad rollout、bubble token
│                          # 替换：attention logit → PFTA 公式
│
└── pfta_model.py          # 待实现
      ├── PFTALayer        # PFTA 公式 + FNO 聚合
      ├── BubbleTokenizer  # φ → bubble token
      ├── FNOEncoder       # φ(256²) → z(32²)
      ├── FNODecoder       # z(32²) → φ(256²)
      └── PFTAModel        # 整体模型 + 条件参数嵌入

train_pfta.py              # 训练脚本：L_PDE + L_energy + L_IC（无 L_data）
```

---

## 十二、下一步实施顺序

1. **确认 FD 仿真图正确**（当前）
2. **T1 数值仿真**：4 气泡 + 剪切，生成 T1 演化过程（FD 验证，不用于训练）
3. **实现 `pfta_model.py`**：
   - PFTALayer（PFTA 公式 + stop-gradient + FNO）
   - 条件参数嵌入（σ_αβ, β̃）→ 支持反演
   - FNO encoder/decoder
4. **实验 1-2**（接触角 + 融合），验证 PFTA 可从方程出发复现 FD 结果
5. **实验 6**（参数反演）——直接证明"非他不可"
6. **实验 5**（β̃-σ 相图）——Hero Figure
7. **理论证明**（9.1-9.4）

---

## 参考文献

- Steinbach et al. (1996): Physica D — MPF 原始论文
- Vakili, Steinbach, Varnik (2020): Sci. Rep. — Fig.2 基准，融合机制
- Ramsauer et al. (2020): ICLR — Hopfield Networks is All You Need
- Ota & Karakida (2023): Neural Comput. — Attention as Boltzmann machines
- NanxiiChen et al. (2025): J. Comput. Phys. — PF-PINNs（NTK、GAR）
- Sohaib et al. (2025) — CHNS 变密度 NS 耦合
- Zhang et al. (2025) — Autoregression-Free Neural Operators（FNO 编解码器）
