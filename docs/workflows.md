# Running the analysis code

Start at the repository root. Use Python 3.10 or later and install the base packages with `python -m pip install -r requirements.txt`. For the Figure 2 regression example also install `python -m pip install "scikit-learn>=1.3" numba`. Numba accelerates the integrator and can be omitted at the cost of longer runtimes. Limiting BLAS threads to one can improve the speed of small regressions. The reference examples were tested with Python 3.13.8, NumPy 2.2.3, SciPy 1.16.3, scikit-learn 1.9.0 and Numba 0.67.0.

The [figure guide](figures.md) gives the R commands for redrawing Figs. 2-6 from the released tables. The Python examples below perform calculations independently of the reported outcome tables. They illustrate the methods and permit new runs. The historical batch drivers, Julia SparseBayes fits, exact larger network realizations and clinical preprocessing environment are outside this distribution.

## Figure 2

~~~sh
python -m methods.benchmark
python -m methods.benchmark --grid
~~~

The first command evaluates one trajectory. The second is computationally expensive. It runs six couplings, four concentrations and five seeds with two observation lengths and three noise levels per trajectory. The same clean trajectory and noise realization supply both prefixes and all noise levels. The output reports the target order and four estimates. A missing order indicates that no candidate met the tolerance.

The implementation uses RK4, five quadrature points, a training fraction of 0.8 and an eight-observation gap. It estimates the Poisson direction from training data and compares bridge risks, coefficient energy and two held-out regression dictionaries. The accessible Python implementation uses scikit-learn ARDRegression in place of the original Julia SparseBayes solver. Hyperparameter updates and stopping rules differ. Use the archived result tables for the exact reported recovery counts. The tests also check the analytical curves, including their limits at unit concentration.

## Figures 3 and 4

~~~sh
python -m methods.rollouts
python -m methods.rollouts --nodes 8 --radius 0.3
python -m methods.rollouts --nodes 16 --radius 1.0
~~~

The default runs are small examples. Set `--train-seconds 50 --seconds 5 --pairs 16` for 16 training and 32 test antithetic pairs. Choose `--seconds 50` or `--seconds 200` for longer, more memory-intensive rollouts. The rotating frame removes common drift. Set `--b` to change the return coupling. The larger examples use newly seeded networks. Each receiver keeps its pairwise background while the motif term is deleted, projected or replaced by a gradient-matched sum of sines.

The functions in [rollouts.py](../methods/rollouts.py) expose the initial direction for tube sampling, gradient penalties, a quadratic risk matching calculation, perturbation gains and first-order propagation. The reported example endpoints use pairwise first Fourier moments. The single-motif propagation uses source phases relative to the receiver, with the displacement defined as reduced minus full. The examples do not regenerate the historical matched-candidate ensemble, its classification counts or the original certificate searches. See [dynamics.py](../methods/dynamics.py) for evaluating bounds given certified constants.

## Figure 5

~~~sh
python tools/verify_fig5.py
python -m methods.contact_sampling --seed 1
~~~

The verifier reconstructs 28 exact risks and 42 order choices from the contact topology and checks the archived Monte Carlo summaries. The second command independently samples eight batches of 2,048 states at each of seven concentrations. Expect sampling variation. The source columns in compiled coefficients follow the sorted node labels, starting at zero.

## Figure 6

~~~sh
python -m methods.record_analysis
~~~

This command generates two artificial oscillator arrays in memory. It requires no input files and writes no analysis outputs. The artificial signals exercise the workflow only. They do not estimate any property of the clinical cohort.

For a local, authorized analysis, `analyze_record(preictal, ictal, receivers=None, seed=0, repeats=200)` accepts two finite arrays of shape (channels, samples), with matching channel order and sampling frequency 1,024 Hz. Each array corresponds to a previously filtered 30-80 Hz interval. Acquisition, clinical annotation, referencing and bandpass filtering precede this interface. Use zero-based receiver indices. By default the function processes all receivers, one at a time. Dense design matrices for long intervals can require substantial memory.

1. Partition each interval chronologically (60%, 20%, 20%) with a four-second gap at each boundary. Estimate phases independently within each segment. Screen nine-sample windows using training amplitude references. Weight the available intervals equally before conditioning on synchrony.
2. Freeze synchrony tertiles from training. Fit the own-history model from 18 standardized features and their 171 quadratic products, then hold it fixed for both coupling fits. The original study reused cached own-history fits. The public workflow recomputes them locally.
3. Project the same full coupling separately in each state. Select ridge penalties and the lowest order meeting the 0.05 variance criterion on validation data. Test responses do not enter selection. Orders are empirical candidates in the specified dictionary.
4. Evaluate held-out approximation and response errors separately. Response MSEs are ordered as own history, full, pairwise, then candidates one through four. Task support requires a positive full gain, retention of at least 90% of that gain, and failure of every lower candidate to retain it. Joint support also requires the test approximation criterion.
5. Resample occupied two-second blocks within each available test interval using shared draws across states and fixed models. Set a reproducible seed per record when working locally. Missing support is reported separately. The fractions describe stability under resampling.

The function returns summaries to the caller in memory. Treat any summaries derived from restricted inputs as restricted. Keep all such inputs and outputs outside the repository. The public code contains no clinical file reader, identity mapping, fitted clinical parameters or recording cache. See [privacy scope](../PRIVACY.md).

## Validation

~~~sh
python -m unittest discover -s tests -v
python tools/check_release.py --history
~~~

The tests use artificial inputs and analytical comparisons, including a check that changing held-out signals leaves validation selection unchanged. The release audit needs a Git checkout. It checks the index and reachable history. It cannot replace a manual review of provenance.
