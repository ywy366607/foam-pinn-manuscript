# Physics-Informed Graph T1 Model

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

Learned event time tau: 0.661675
Final training row: {'epoch': 1499.0, 'loss': 2.05411958694458, 'plateau': 0.1017862930893898, 'obstacle': 0.000598346465267241, 'lengths': 0.0004260677669662982, 't1': 0.00011103892757091671, 'initial': 0.00046098604798316956, 'event': 0.10085421055555344, 'smooth': 4.28625844506314e-06, 'tau': 0.6616212129592896, 'old_len_tau': 0.06087587773799896, 'new_len_tau': 0.8371065258979797}

This is still a local ideal dry-foam model. It becomes an experimental
simulation only after replacing/validating the image-free losses with measured
foam graph sequences from microscopy frames.
