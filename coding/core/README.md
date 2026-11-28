# Shared analysis code

- [`imf.py`](imf.py) defines the stellar initial mass functions (IMFs) used in the analysis, including the continuous piecewise power laws for the Kroupa variants.
- [`pit_core.py`](pit_core.py) provides the shared Monte Carlo and kernel machinery for estimating the distribution of maximum stellar mass conditional on cluster mass. The probability integral transform (PIT) uses that distribution to assign each observation a model percentile.

These modules are imported by the analysis scripts. See the [script run order](../README.md) for entry points.
