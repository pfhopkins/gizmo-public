# sink_periodic_face_crossing

An accreting sink that drifts through a face of a periodic box with periodic gravity (tree + Ewald
correction), the configuration of the periodic-box star-formation runs. No other test builds the
three-dimensional Ewald path together with sinks.

| | |
|-|-|
| problem | the `shu1977` collapse (10 Msun singular isothermal sphere, 128000 cells, c_s = 0.2 km/s), whole cloud drifting at 0.5 km/s along +x |
| box | 4.34 pc, periodic for gas and gravity; the sphere radius is 0.27 pc, so images are negligible |
| runs | `cross`: cloud centre 0.004 pc below the x = BoxSize face, the sink crosses it at t = 0.008. `shift`: the same state moved by half a box length; nothing reaches a face |
| check | final enclosed mass (sink + gas within 30 sink radii of the sink; `Sink_Radius` is 1.02e-5 pc here, so 3.1e-4 pc) of `cross` within 2.5% of `shift`. The sink-mass ratio is printed for information only |

A periodic box is translation invariant, so the two runs describe the same collapse, but not bit for
bit: the face position, the rank layout and the threads all change round-off. That matters for the
sink mass. The sphere has no net angular momentum, yet particle noise sometimes spins up a small
rotationally supported disk around the sink (onset anywhere from t = 0.003 to 0.018), which holds 5
to 7% of the mass the sink would otherwise have by the end. Whether the disk forms is decided by
round-off: perturbing the initial positions by 1e-13 pc gives it in 5 of 12 runs, with or without a
face crossing. The final sink masses of two healthy runs can therefore differ by 7% either way. The
enclosed mass counts the disk together with the sink, and its cross/shift ratio stayed within 0.25%
over 30 healthy run pairs on various layouts.

The check is sensitive to any state that stops being consistent across the wrap: a sink integrated on
an unwrapped trajectory while its tree nodes sit at the wrapped position has its mass misplaced for
every walk that uses those nodes as multipoles, the infall onto it slows, and the enclosed mass falls
behind (5 to 20% by the end of this run).

`TreeDomainUpdateFrequency` is 0.2 on purpose. At 0.005 a run this small rebuilds its tree every
~80 steps, which repairs node moments before they can act. What matters is the number of steps
between rebuilds: the lag appears from ~270 (0.02 here) and 0.2 gives ~1900, for a robust signal.
A 2e7-cell run has tens to hundreds of steps between rebuilds at 0.02.

The ICs are made by `make_sink_periodic_face_crossing_ics.py` from the `shu1977` ICs.
