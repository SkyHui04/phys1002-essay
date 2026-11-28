# Gate 5: Bayesian sampling-model comparison

This stage compares three generative models: random sampling from a universal IMF (H0), optimal sampling (H1), and random sampling with an IMF upper limit that varies with cluster mass (H2). The primary fit uses clusters aged 5 Myr or younger. The selection-only hypothesis was evaluated in [Gate 3](../gate3/README.md).

- [`imf_param.py`](imf_param.py), [`models.py`](models.py), and [`engine.py`](engine.py) define the parameterised IMF, models, and fitting machinery.
- [`gate5_fit.py`](gate5_fit.py) runs the model fits. [`gate5_splits.py`](gate5_splits.py) compares catalogue and mass subsets; [`gate5_age.py`](gate5_age.py) tests an age trend separately.
- [`gate5_predictive.py`](gate5_predictive.py), [`gate5_validate.py`](gate5_validate.py), and [`gate5_recovery.py`](gate5_recovery.py) check predictive adequacy, numerical validation, and parameter recovery. [`fig_bayes.py`](fig_bayes.py) produces the Bayesian comparison figure.

See the [preregistration](../../doc/gate5-preregistration.md), [run order](../README.md), and [results](../../results/gate5/README.md).
