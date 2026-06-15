# Hybrid physics-informed topology optimizer for foam T1

## Position

The target should not be a neural copy of Surface Evolver.  Surface Evolver is
the correct physical reference for capillary surfaces, but its main role here is
to define the variational problem and provide a benchmark.  The proposed method
should instead solve a harder problem:

> Predict continuous curved-film deformation, T1 event timing, topology choice,
> and possible cascades under external loading and obstacles.

This is a hybrid continuous-discrete problem.  A single continuous PINN is not
the cleanest formulation because T1 is a topology-changing event.

## State

Represent the foam as a planar cellular complex

\[
\mathcal G=(V,E,F),
\]

where \(V\) are Plateau vertices, \(E\) are liquid films, and \(F\) are bubble
faces.  Each film is a curve, not a straight segment:

\[
\mathbf r_e(s,t), \quad s\in[0,1].
\]

Possible curve parameterizations:

- circular arcs, if the pressure jump is constant along an edge;
- cubic Bezier/B-spline control points;
- Surface-Evolver-like refined polylines.

The key is that the unknown is the curve geometry of every film plus bubble
pressures:

\[
\Theta(t)=\{\mathbf r_e(s,t), p_f(t), \mathbf x_v(t)\}.
\]

## Continuous Physics Layer

For a fixed topology \(\mathcal G\), impose physics by residuals rather than
trajectory labels.

### Young-Laplace residual

For a film separating bubbles \(i\) and \(j\),

\[
R_{\mathrm{YL},e}(s,t)=
\gamma_e \kappa_e(s,t) - \left(p_i(t)-p_j(t)\right).
\]

Straight films are only a special case with zero pressure jump.  A professional
model must allow curved liquid films.

### Plateau vertex residual

At every three-film junction,

\[
R_{\mathrm{P},v}(t)=
\sum_{e\ni v}\gamma_e \mathbf t_{e,v}(t).
\]

For equal surface tension, this gives the familiar local \(120^\circ\) rule.

### Bubble area constraint

For every bubble face,

\[
R_{\mathrm{A},f}(t)=A_f(t)-A_f(0).
\]

For weak gas compressibility, replace this by an equation of state term.

### Obstacle and substrate constraints

For a solid obstacle described by signed distance \(\phi(\mathbf x,t)\),

\[
R_{\mathrm{obs}}=\mathrm{softplus}(-\phi(\mathbf r_e(s,t),t)).
\]

This gives differentiable no-penetration.

### Optional dynamics

For quasi-static foam, minimize the above residuals at each loading step.
For viscous rearrangement, use an overdamped residual:

\[
\eta \partial_t \mathbf r_e =
-\frac{\delta E}{\delta \mathbf r_e}.
\]

## Discrete T1 Layer

T1 is a discrete event, so it should be treated as a topology action:

\[
a=(e,\pi),
\]

where \(e\) is the collapsing film and \(\pi\) is the reconnection pairing.

The event is physically legal only if:

- the candidate film length approaches a critical value;
- the reconnection preserves a valid planar cellular complex;
- the post-event topology admits a low-residual curved-film solution;
- obstacle, area, and Plateau constraints remain feasible.

For each candidate action \(a\), define a score:

\[
J(a)=
\min_{\Theta_a}
\mathcal L_{\mathrm{phys}}(\mathcal G_a,\Theta_a)
+ \lambda_{\mathrm{event}}\mathcal L_{\mathrm{event}}
+ \lambda_{\mathrm{legal}}\mathcal L_{\mathrm{topo}}.
\]

Then choose

\[
a^*=\arg\min_a J(a).
\]

This is the part where discrete optimization naturally enters.

## Discrete Optimizers

Several outer optimizers are valid:

- exhaustive enumeration for one-step local T1;
- beam search for short T1 cascades;
- genetic/evolutionary algorithms for longer event sequences;
- Monte Carlo tree search when cascades branch strongly;
- a graph transformer policy as a proposal distribution.

The graph transformer should not replace physics.  It should propose likely
events:

\[
q_\psi(a \mid \mathcal G,\Theta,\text{loading}),
\]

then the physical residual score \(J(a)\) accepts, rejects, or reranks them.

This makes the transformer useful for nonlocal propagation without becoming a
black-box simulator.

## Why This Is Not Neural Surface Evolver

Surface Evolver solves a continuous variational problem for a given topology and
uses local topological operations.  The proposed method targets:

- event timing prediction;
- topology-action selection;
- nonlocal cascade search;
- differentiable coupling to loading and obstacles;
- amortized inference across many geometries and boundary conditions;
- optional inverse calibration from experiments.

The novelty is not "a neural network also minimizes film length."  The novelty
is a physics-informed continuous-discrete event solver for foam rearrangement.

## Minimal Implementable System

1. Build a half-edge cellular complex for a small quasi-2D foam cluster.
2. Represent every film as a cubic Bezier curve or refined polyline.
3. Train/optimize continuous geometry with residuals:
   \[
   \mathcal L_{\mathrm{YL}}+
   \mathcal L_{\mathrm{P}}+
   \mathcal L_{\mathrm{A}}+
   \mathcal L_{\mathrm{obs}}.
   \]
4. Enumerate all internal films whose length is near threshold.
5. For each candidate T1, perform a short continuous relaxation under the new
   topology.
6. Choose the topology with the best post-event physical feasibility score.
7. Replace exhaustive search by graph-transformer-guided beam search once the
   physics loop is correct.

## Paper Claim Skeleton

> We propose a hybrid physics-informed topology optimizer for quasi-2D foam
> rearrangement.  Curved liquid films are governed by Young-Laplace and Plateau
> residuals, while T1 events are formulated as discrete topology actions solved
> by event search.  A graph transformer optionally amortizes the event proposal
> distribution, enabling nonlocal cascade prediction under obstacles without
> relying on labelled trajectories.

