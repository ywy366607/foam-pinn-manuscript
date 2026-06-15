# Quasi-2D Dry-Foam Vertex Model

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
`t1_threshold = 0.07`. The old H topology is replaced by a V
topology, seeded with a short new film normal to the collapsed one, then solved
again by Plateau force balance.

Detected T1: frame 87 at strain 0.7311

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
