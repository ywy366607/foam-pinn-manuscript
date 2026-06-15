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
- max_shear: 1.2
- critical_length: 0.085
- nucleation_length: 0.035
- area_weight: 0.18
- obstacle_weight: 70.0
- viscous_weight: 7.0

Event summary:

- event_frame: -1
- event_time: nan
- final_topology: old
- final_central_length: 0.448947
- final_max_area_error: 4.147550e-01
- final_max_obstacle_penetration: 5.695335e-02
- final_plateau_residual: 3.297009e-01
