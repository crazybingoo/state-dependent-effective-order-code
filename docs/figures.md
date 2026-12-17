# Main figures

| Figure | Material and reproduction |
|---|---|
| 1. Framework | [Manuscript schematic](../figures/Fig_1.png). The panels illustrate the mathematical construction. |
| 2. Projection and order | [Plot](../r_figures/Fig_2/make_fig_2.R) and [manuscript artwork](../figures/Fig_2.svg). Inputs are analytical_risks, order_intervals and recovery_by_condition. The benchmark_groups and benchmark_overall tables give synthetic recovery counts. |
| 3. Feedback and error bounds | [Plot](../r_figures/Fig_3/make_fig_3.R) and [manuscript artwork](../figures/Fig_3.svg). Inputs are response_obstruction, stability_counterexample, matched_outcomes, prediction_accuracy and certificate_budget_ratios. |
| 4. Network simulations | [Plot](../r_figures/Fig_4/make_fig_4.R) and [manuscript artwork](../figures/Fig_4.svg). Inputs are larger, network_metrics and network_traces. The last table reports simulated phase chord errors over time. |
| 5. Contact hypergraph | [Plot](../r_figures/Fig_5/make_fig_5.R) and [manuscript artwork](../figures/Fig_5.svg). Inputs are hyperedge_counts, network_risks and network_orders. The network_monte_carlo table gives the individual numerical replicates. |
| 6. Neural recordings | The [plot](../r_figures/Fig_6/make_fig_6.R) reads the previously released candidate-curve and paired-order statistics. See [coverage and column definitions](results.md). |

The tables for Figs. 2–5 are CSV files in [data/figures](../data/figures). The R scripts regenerate quantitative panels from tabulated values. Typography, spacing and editorial annotations can differ from the manuscript artwork. The saved simulation outcomes allow the plots to be reproduced without rerunning the original simulation batches. The [phase observation code](../methods/phase_observations.py) provides the study Fourier dictionary, phase and amplitude extraction, integral features and held-out task classification. The [ridge solver](../methods/observation_solver.py) fits the coupling increment. The neural figure can be redrawn without access to recordings. The [array-based workflow](../methods/record_analysis.py) covers the analysis from prefiltered intervals through held-out testing and resampling. Rerunning the clinical analysis requires authorized access to restricted inputs. See the [workflow guide](workflows.md) for runnable examples and the scope of the reference implementations.

## Render the figures

Install R with ggplot2 (3.5 or later), patchwork, scales, ragg and svglite. Run the commands from the repository root. Outputs are written as PNG, SVG and PDF under `outputs/`. Set the `ORDER_FIGURE_OUTPUT` environment variable for a different directory.

~~~sh
Rscript r_figures/Fig_2/make_fig_2.R
Rscript r_figures/Fig_3/make_fig_3.R
Rscript r_figures/Fig_4/make_fig_4.R
Rscript r_figures/Fig_5/make_fig_5.R
Rscript r_figures/Fig_6/make_fig_6.R
~~~

## Contact data

Figure 5 uses the [static contact hypergraph distributed by Austin R. Benson](https://www.cs.cornell.edu/~arb/data/contact-high-school-labeled/), derived from the [SocioPatterns high school contact study](https://sociopatterns.org/datasets/high-school-contact-and-friendship-networks/). We redistribute the original edge list. Each line contains the anonymous node numbers of one hyperedge. The calculation retains all edges of sizes two through four. The seven size-five edges are present in the original list and excluded during analysis. State concentrations describe the prescribed dynamics.

Credit the SocioPatterns collaboration, R. Mastrandrea, J. Fournet & A. Barrat, *Contact Patterns in a High School* ([PLOS ONE, 2015](https://doi.org/10.1371/journal.pone.0136497)), and P. S. Chodrow, N. Veldt & A. R. Benson, *Generative hypergraph clustering* ([Science Advances, 2021](https://doi.org/10.1126/sciadv.abh1303)). The contact data and adaptations are subject to [Creative Commons Attribution–NonCommercial–ShareAlike 3.0](https://creativecommons.org/licenses/by-nc-sa/3.0/).

Run the following command after installing the Python requirements. It reconstructs the network-averaged approximation risks from the edge list and checks the order at each of the six fixed tolerances against the figure tables.

~~~sh
python tools/verify_fig5.py
~~~
