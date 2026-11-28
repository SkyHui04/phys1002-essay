# Gate 3: Cluster-inclusion selection

This stage asks whether the kinds of clusters that make it into the published catalogue could produce the high-mass deficit in maximum stellar mass. [`selection.py`](selection.py) contains the inclusion model. [`gate3_feasibility.py`](gate3_feasibility.py) tests what its priors permit, [`gate3_fit.py`](gate3_fit.py) fits it, and [`gate3_evidence_threshold.py`](gate3_evidence_threshold.py) compares the evidence when inclusion must increase monotonically with maximum stellar mass.

The remaining scripts check covariate trends, predictive fit, parameter recovery, and sensitivity to the assumed cluster population. See the [preregistration](../../doc/gate3-preregistration.md), [run order](../README.md), and [results](../../results/gate3/README.md).
