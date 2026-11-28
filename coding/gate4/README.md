# Gate 4: IMF-dependent cluster masses

Some catalogue cluster masses were extrapolated from star counts using an assumed initial mass function (IMF). This stage applies the same estimator to simulated clusters to measure how much that dependence affects the random-sampling test.

[`counts.py`](counts.py) handles the published star counts, and [`estimator.py`](estimator.py) implements the cluster-mass estimator. [`gate4_cloud.py`](gate4_cloud.py) generates the simulated reference, [`gate4_pit.py`](gate4_pit.py) reruns the percentile test using inferred masses, and [`gate4_recovery.py`](gate4_recovery.py) checks the correction on simulations. [`fig_circularity.py`](fig_circularity.py) visualises the result.

See the [preregistration](../../doc/gate4-preregistration.md), [run order](../README.md), and [results](../../results/gate4/README.md).
