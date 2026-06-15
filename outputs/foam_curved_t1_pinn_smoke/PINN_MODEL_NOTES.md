# PINN curved-film local T1 model

This is a self-supervised PINN implementation.  It does not call Surface Evolver
and does not use Surface Evolver or experimental trajectories as training data.

What the neural networks output:

- liquid-film curve points r_e(s,t), with 16 samples per film;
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
- learned tau: 0.727622;
- topology switching is explicit and discrete, while each topology branch is a PINN solution.

Final logged training metrics:

- loss: 1.458759e+01
- Young-Laplace: 5.721968e-01
- Plateau: 5.815821e-01
- area: 1.780728e-02
- obstacle: 3.575365e-04
- event: 1.075030e-02
- old_l_tau: 6.948881e-02
- new_l_tau: 7.666855e-02
- max_penetration: 1.762976e-01

Limitations:

This is a complete local T1 prototype, not yet a multi-bubble cascade solver.
The next research step is to replace the fixed local old/new action with a
graph/beam-search event proposer over many candidate films.
