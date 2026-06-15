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

Learned event time tau: 0.595543
Final training row: {'epoch': 499.0, 'loss': 3.537778377532959, 'plateau': 0.1826535165309906, 'obstacle': 0.0005424863193184137, 'lengths': 0.0005620353040285408, 't1': 0.00012160485493950546, 'initial': 0.0007447010721080005, 'event': 0.14731210470199585, 'smooth': 3.9548581298731733e-07, 'tau': 0.59543776512146, 'old_len_tau': 0.0758192390203476, 'new_len_tau': 0.7962056398391724}

This is still a local ideal dry-foam model. It becomes an experimental
simulation only after replacing/validating the image-free losses with measured
foam graph sequences from microscopy frames.
