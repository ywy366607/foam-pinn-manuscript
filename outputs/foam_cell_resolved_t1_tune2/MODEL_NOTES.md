# Cell-resolved local T1 foam model

This output fixes the skeleton-only problem: bubbles are represented as closed polygonal faces.

Model state:

- Vertices: two internal Plateau vertices plus four boundary terminals.
- Faces: four explicit bubbles named top, right, bottom, and left.
- Films: straight dry-foam edges with surface energy proportional to total film length.
- Obstacle: a circular excluded disk; sampled film points are penalised if they enter the disk plus clearance.
- T1 rule: when the old central film length falls below the critical length, the half-edge connectivity flips.
- Post-event seed: the new film is initialised as a microscopic edge in the conjugate direction, then relaxed by the same energy. It is not imposed as a final perpendicular constraint.

Important limitation:

This is a controlled local 2D vertex/cell model for the active T1 neighbourhood. It is not yet a paper-grade predictive simulation of the full experimental foam image. A paper-grade version would need segmented experimental cell geometry, calibrated film tension/viscosity/area constraints, and validation against measured T1 time and vertex trajectories.

Run parameters:

- frames: 90
- max_shear: 1.85
- critical_length: 0.085
- nucleation_length: 0.035
- area_weight: 0.04
- obstacle_weight: 500.0
- viscous_weight: 2.0

Event summary:

- event_frame: 67
- event_time: 0.752809
- final_topology: new
- final_central_length: 2.458063
- final_max_area_error: 2.493193e+00
- final_max_obstacle_penetration: 0.000000e+00
- final_plateau_residual: 4.313513e-01
- event_shear: 1.392697
- event_central_length: 0.076698
- pre_event_adjacency: top-bottom shared central film
- post_event_adjacency: left-right shared central film
