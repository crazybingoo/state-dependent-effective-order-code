# Effective order and dynamical reduction in hypergraphs under different state distributions

Mathematical methods, source data for the main figures, plotting code, and selected empirical results accompanying the manuscript.

For a fixed coupling, the state distribution changes the approximation error assigned to each interaction order. The code implements Fourier projection for a Poisson family, projection under independent product distributions, residual propagation, and bounds based on contraction. The [workflow guide](docs/workflows.md) explains how to run the reference simulations, sample the public contact hypergraph and test the SEEG analysis with artificial oscillators.

See the [figure-by-figure guide](docs/figures.md) for input files, plotting commands, contact-data attribution and the scope of reproduction.

## Contents

| Path | Purpose |
|---|---|
| [methods/projection.py](methods/projection.py) | Fourier moments, admissible anchors, exact projection risks, and order selection |
| [methods/hypergraph.py](methods/hypergraph.py) | Centered-product projection for a prescribed hypergraph coupling |
| [methods/dynamics.py](methods/dynamics.py) | Residual propagation, local response matching, contraction rates, and trajectory bounds |
| [methods/estimation.py](methods/estimation.py) | Weighted finite-dictionary projection and bounded-loss intervals |
| [methods/demo.py](methods/demo.py) | Small deterministic examples generated entirely in memory |
| [r_figures/](r_figures/) | R scripts for the five quantitative figures |
| [data/](data/) | Analytical curves, simulation results and public contact hypergraph |
| [figures/](figures/) | Manuscript schematic and vector artwork for Figs. 2–5 |
| [methods/observation_solver.py](methods/observation_solver.py) | Ridge estimation with instantaneous feature scaling |
| [methods/poisson_bridge_kernel.py](methods/poisson_bridge_kernel.py) | Independent bridge-kernel implementation |
| [tests/](tests/) | Numerical consistency checks and release-policy tests |
| [docs/methods.md](docs/methods.md) | Mathematical conventions and function assumptions |
| [docs/manuscript.md](docs/manuscript.md) | Connection between manuscript topics and code |
| [results/](results/) | Selected SEEG experimental statistics with P/S study labels |
| [docs/results.md](docs/results.md) | Result-table definitions, coverage, and privacy boundaries |

## Analysis workflows

| Python module | Scope |
|---|---|
| [benchmark](methods/benchmark.py) | Figure 2 synthetic observations, projection and ARD comparisons |
| [rollouts](methods/rollouts.py) | Figures 3-4 autonomous trajectories, feedback and perturbation analysis |
| [contact_sampling](methods/contact_sampling.py) | Figure 5 independent Monte Carlo calculations |
| [record_analysis](methods/record_analysis.py) | Figure 6 array-based estimation, selection, testing and block resampling |

## Run

Python 3.10 or later:

```bash
python -m pip install -r requirements.txt
python -m methods.demo
python -m methods.record_analysis
python -m methods.rollouts
python tools/verify_fig5.py
python -m unittest discover -s tests -v
python tools/check_release.py --history
```

The examples and tests require no clinical inputs. See [installation and examples](docs/workflows.md) for optional regression dependencies, input conventions and differences from the historical runs.

## Scope of this repository

This repository contains source code, documentation, and reviewed experimental statistics. In result tables, P labels identify study participants and S labels identify records; no connection to real identities is supplied. Receiver indices are numerical study indices, not anatomical or electrode labels. See the [result guide](docs/results.md) and [publication policy](PRIVACY.md).

SEEG recordings, signal segments, clinical records, identifying information, identity lookup tables, electrode locations, and fitted clinical model parameters are not distributed. P/S labels are pseudonyms, not a guarantee of anonymity by themselves; the released fields are limited to experimental outcomes.

The manuscript contains the scientific results and Methods. The repository does not depend on a separate information document. The contact hypergraph is accompanied by its [source and reuse terms](docs/figures.md#contact-data). The empirical plots use the existing statistical tables in this repository.

## Validation

The numerical tests compare projection against analytical expressions and independent quadrature, check the residual-forcing sign, verify contraction-bound evaluations, and exercise weighted projection. The [release check](tools/check_release.py) restricts tracked paths, checks result schemas and cell types, and scans committed text including reachable history. Automated checks complement manual review; they cannot establish that arbitrary numerical constants are free of sensitive provenance.

## License

The [MIT License](LICENSE) covers the original Python and R code and its accompanying software documentation. Data, results tables, figures and third-party materials are excluded from this grant. The [contact data terms](docs/figures.md#contact-data) apply separately. The software license confers no right to access or distribute clinical information.
