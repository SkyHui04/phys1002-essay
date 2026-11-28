A **node grid** in \((\alpha,\log M_{\rm up})\):

* \(\alpha\): 9 nodes, \(2.00\)–\(2.70\) step \(0.0875\)
* \(\log_{10}M_{\rm up}\): 38 nodes, \(0.70\)–\(2.50\) step \(0.05\), plus the
  canonical \(\log_{10}150\) so V1 can be exact
* 342 nodes, \(5\times10^5\) clusters each, common random numbers (same seed, same
  \(N\) draws, same uniforms) so the log-likelihood is smooth in \(\theta\)

The \(\log M_{\rm up}\) floor is **0.70 (5 \(M_\odot\))**, not the prior's 1.30:
H2 evaluates the density at the *implied* per-cluster
\(\log M_{\rm up,0}+\beta(x_i-3)\), which reaches \(\sim1.0\) for the lowest-mass
clusters. A grid must cover the values the model implies; with the floor at 1.30,
20–40 % of clusters sat on a boundary and H2's evidence was an unquantified lower
bound (amendment A4).

For each node and each cluster, store the **conditional density**
\(D_{ij}=p(\log m\mid x_i^{\rm obs},\theta_{\rm node})\) on a 160-point \(\log m\)
grid over \([-1.10,2.60]\), after marginalising the joint density over the
\(M_{\rm ecl}\) error with the cluster's own \(\sigma_{x,i}\) (240-bin \(\log M\)
grid over \([0.20,6.20]\)). Rows hold *probability mass per bin* and are normalised,
so \(\sum_j D_{ij}=1\) and no bin-width factor is applied later.

Evaluation at arbitrary \(\theta\):

1. arithmetic bilinear interpolation over the four surrounding nodes, renormalise
   each row, hard-truncate \(D_{ij}=0\) for \(m>M_{\rm up}(x_i)\).
   (Arithmetic beats geometric here: V3 is 0.0–0.4 in \(\ln L\) versus 0.1–1.3.)
2. \(p_i=\sum_j D_{ij}(\theta)\,N(y_i;y_j,\sigma_{y,i}^2+\sigma_{\rm int}^2)\).
   The kernel is a normalised *density*, so \(\sum_j D_{ij}K_j\) is already the
   predictive density: multiplying by \(\Delta\log m\) would add a
   \(\theta\)-independent constant that is harmless within a model but corrupts every
   Bayes factor against H1 (amendment A6).
3. \(\ln L=\sum_i\ln p_i\).

Cost \(\approx1\) ms per evaluation, so nested sampling and MCMC are cheap.

### 3.3 Validation gates (must pass before any fit)

| id | check | result |
|---|---|---|
| V1 | engine at \((2.35,150,\sigma_{\rm int}=0)\), fixed 0.249 dex global kernel, reproduces the published PIT on the same 125 clusters | median \(u=0.2353\) vs 0.2351; \(\Delta=0.0853\) vs 0.0857; max \(\lvert\Delta u\rvert=0.0064\); corr \(=0.999987\); KS \(p=6.8\times10^{-11}\) |
| V2 | interpolation at a node returns that node's density | max error \(1.3\times10^{-14}\) |
| V3 | off-node interpolation vs directly generated clouds, at points within 10 log units of the maximum, \(\sigma_{\rm int}=0.10\) | \(\lvert\Delta\ln L\rvert=0.23,0.23,0.45\) (cloud-to-cloud noise alone is 0.6–1.2) |
| V4 | `sorted_mmax` vs brute-force inversion of \(\Phi_>\) at the observed masses | max relative error \(<10^{-3}\) |
| V5 | H2 nests H0 at \(\beta=0\); H0-age nests H0 at \(\eta=0\) | \(<10^{-6}\) in \(\ln L\) |
| V6 | per-cluster bandwidth variant | \(\Delta=0.0853\) (vs 0.0857 global), reported as a labelled model choice |

V1 is the regression anchor: the engine is only trusted if it lands on the published
number. The published \(\Delta=0.0792\) is the 127-cluster value; on the 125 clusters
with errors it is 0.0857, which is the number compared here.

The one large V3 deviation is at \((2.20,2.10)\), 48 log units below the maximum: it
carries weight \(e^{-48}\) in the evidence and cannot affect any reported quantity.
It is recorded in `validation.csv` as a labelled diagnostic rather than hidden.
