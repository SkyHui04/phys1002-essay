# Gate 2: Catalogues and random-sampling baseline

[`extract_tables.py`](extract_tables.py) parses the published Weidner et al. and Maschberger & Clarke tables. [`build_dataset.py`](build_dataset.py) resolves duplicates and assembles the analysis catalogue. See the [data guide](../../data/README.md) for provenance and the duplicate rules.

[`baseline.py`](baseline.py) generates the random-sampling reference. [`pit_test.py`](pit_test.py) compares the observed stellar maxima with that reference at each cluster's mass and checks whether their percentiles are uniform. [`fig_baseline.py`](fig_baseline.py) handles baseline visualisation. The [Gate 2 outputs](../../results/gate2/README.md) include the per-cluster percentiles and sensitivity tests.
