# Surface-Evolver-style PINN

This run does not call Surface Evolver and does not use trajectory labels.
The neural networks predict vertex coordinates and face pressures from time.
The self-supervised loss encodes the same 2D string-model ingredients used in
Surface Evolver foam examples: film length energy, body area constraints, and
topological T1 branch switching.

Physical state:

- old topology: top/bottom bubbles share the central film.
- new topology: left/right bubbles share the central film.
- faces are explicit bubble bodies, not a plotted skeleton.
- learned event time tau: 0.719131

Final training values:

- loss: 1.663437e+00
- old_force: 1.343405e-01
- new_force: 5.138149e-01
- area: 1.711377e-03
- boundary: 4.084297e-02
- obstacle: 1.107342e-03
- event: 7.688170e-04
- old_l_tau: 5.541525e-02
- new_l_tau: 5.621321e-02

Important limitation:

This is the correct PINN formulation layer for a local 2D foam T1, but it is
still a small local cellular complex.  A paper-level result should extend this
same loss to a larger foam cluster, add robust half-edge topology operations,
and validate predicted T1 time/vertex paths against experiment or a trusted
Surface Evolver benchmark.
