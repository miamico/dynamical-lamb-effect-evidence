# Experimental signatures of the dynamical Lamb effect in a trapped ion and superconducting circuits

The main analysis tests spin–phonon pair creation in Cheng and colleagues’ trapped-ion simulator. The slow-detuning fit uses all 30 published pump-on phonon readings and predicts seven spin readings withheld from fitting. The second figure compares two pump mechanisms in a superconducting qubit–resonator experiment.

The [LaTeX manuscript](../paper/main.tex), [bibliography](../paper/references.bib), [illustrated Markdown edition](../paper/manuscript.md), and [figures](../paper/figures/) are in the paper directory. Appendix C gives the experiment comparison. The [extended table](../notes/extended_evidence_table.md) documents the individual preparations, measurements and limits in more detail.

## Build the article

Run `latexmk -pdf main.tex` from the [paper directory](../paper/) with a standard TeX Live installation, or import that directory into Overleaf. For a manual build, run `pdflatex main`, `bibtex main`, then `pdflatex main` twice. The numeric style `dle.bst` and a compiled bibliography `main.bbl` are included.

## Reproduce the ion analysis

Run the commands in this section from [analysis/ion](ion/).

Equation (8) in Appendix B treats the spin detuning as constant during each shot and Gaussian across shots. Only the coupling is adjusted. The code keeps the archival key `white_dephasing_eq7` for the white-dephasing comparison. An independently implemented block solver checks both fits and repeats them with graphical inverse-variance weights.

    OPENBLAS_NUM_THREADS=1 python independent_regression.py


Use Python 3.11 or newer. The numerical dependencies are NumPy, SciPy, NLopt, Matplotlib, Pillow, PyMuPDF and threadpoolctl. The two independent fit implementations were checked with SciPy 1.17.0 and NLopt 2.11.0. Setting `OPENBLAS_NUM_THREADS=1` speeds up these small-matrix calculations. The tables needed for the calculations are included.

| Command | What it tests |
| --- | --- |
| `python ion_rate_uncertainty.py` | Fits all 30 mean phonon occupations, repeats the optimizer from multiple starts, cross-checks with NLopt, compares weights and phase assumptions, and computes fixed-time wild-bootstrap and profile intervals. Writes `inputs/ion_rate_uncertainty.json`. The earlier 21-point subset is retained as a selection check. |
| `python ion_forward.py` | Predicts the lossless one-period splitting and the open-system spin and motion using the reported parameters, checks the phonon cutoff, and saves `inputs/ion_forward.csv` and `inputs/ion_forward.json`. The empirical frequency estimator applied to this prediction at all 30 sampling times gives 2.142 kHz. |
| `python ion_model_fit.py inputs/fig2_all_phonons.csv` | Fits the sole free rate in the white-dephasing model. Its late-cycle envelope fails. Treat its optimum, profile and preparation/noise derivatives as diagnostics of that model. Output is archived in `inputs/ion_model_fit.json`. |
| `python cheng_checks/cheng_joint.py` | Reconstructs the waveform-ratio comparisons for the two branches in Cheng Fig. 3 and the population and coherence checks from Fig. S1. The two data sources and their readout assumptions are documented in `cheng_checks/README.md`. |
| `python ion_envelope_check.py` | Compares the model envelope with the sampled extrema in each cycle and reports the spin/phonon RMS. Output is archived in `inputs/ion_envelope_check.json`. |
| `python ion_noise_model.py` | Fits the white and shot-to-shot Gaussian-detuning models to the 30 Fig. 2 phonon markers. It scores the seven spin markers held out from rate fitting and predicts the last 15 phonon readings after fitting the first 15. It estimates conditional rate intervals and profiles the noise width on the supplied grid. The results and curves are in `inputs/ion_noise_model.json` and `inputs/ion_noise_model_curves.csv`. A separate two-panel version of the fit and held-out predictions is in [PDF](../paper/figures/ion_noise_model.pdf) and [PNG](../paper/figures/ion_noise_model.png). |
| `python ion_noise_sensitivity.py` | Independently checks the stationary-detuning integral, the zero-width case, and the cutoff and quadrature convergence. Only the coupling is fitted. Output is archived in `inputs/ion_noise_sensitivity.json`. |
| `python ion_width_refinement.py` | Refines the approximate profile upper crossing with a continuous optimizer and an independent 25-node detuning average. The result is in `inputs/ion_width_refinement.json`. |
| `python sequential_squeezing_check.py` | Bounds a completed squeezing stage followed by number-conserving exchange using the early spin and phonon readings. Output is archived in `inputs/sequential_squeezing_check.json`. |
| `python cheng_checks/branch_rate_audit.py` | Recomputes the absolute Fig. 3(a,c) rates, readout spread and Fig. 3(d) projected-number contrast. Output is in `cheng_checks/branch_rate_audit.json`. |
| `python cheng_checks/fig3d_model_check.py cheng_arxiv_2510.23050v1.pdf` | Extracts the authors’ solid Fig. 3(d) curves under both sides of an overlapping marker, with a separate interpolation check. Output is in `cheng_checks/fig3d_model_check.json`. |
| `python ../figures.py` | Rebuilds Figures 1 and 2 in PDF and PNG from the distributed tables, saved fit parameters and predicted time trace. |

Halving the empirical Fig. 2 population frequency gives $f/2=1.0164$ kHz, with a conditional 95% interval of 0.9904–1.0414 kHz. The interval assumes the damped-cosine mean, fixed plotted times and independent time-point errors. It applies to this one readout. Fig. 3 spin and motion give central frequencies both above and below the nominal rates. The nominal Hamiltonian coupling for Fig. 2 is 1.0712 kHz. An empirical damped-ensemble frequency need not bound a Hamiltonian matrix element. The upper bound applies to a resolved coherent doublet. The experiment reports the drive settings without their calibration uncertainties or covariance. With external calibration data, `python ion_rate_uncertainty.py --drive-std SD_X_KHZ SD_U --drive-correlation RHO` propagates those inputs into a separate uncertainty on the prediction. No physical uncertainty is attributed to the optimizer starting points. See `cheng_checks/uncertainty_notes.md` for the estimators.

The slow-detuning model assumes a Gaussian Ramsey contrast with a 1 ms decay time, giving a fixed cyclic detuning standard deviation of 0.2251 kHz. It gives a one-parameter phonon fit of 1.0081 kHz (conditional 95% rate interval 0.9974–1.0188 kHz). Held-out spin RMS falls from 0.146 for white noise to 0.046 for slow noise. Early-fit/late-test phonon RMS falls from 0.221 to 0.160. The seven spin measurements favor high excitation. They test a second readout at times used in the phonon fit, and the two models both conserve the predicted spin–motion number difference after allowing for heating. The 15 late phonon points provide a separate time holdout. The 17-point noise-width scan includes zero in its accepted region, so these data do not establish a nonzero width or a particular noise spectrum. The archived white-noise weighted-fit diagnostic of 198.45 is computed at its own optimum. The standardized sums in the new model comparison are evaluated at the unweighted optima.

The measurements come from [Cheng and colleagues](https://arxiv.org/html/2510.23050v1). To regenerate the 30 pump-on points and the independently audited spin and phonon readings, pass the original arXiv v1 PDF to the following command.

```sh
python cheng_fig2_digitize.py cheng_arxiv_2510.23050v1.pdf \
  --output inputs/fig2_all_phonons.csv \
  --peak-output inputs/fig2_peak_check.json \
  --paired-output inputs/fig2_pair_check.csv
```

The complete visible edge of the overlapping spin error bar gives $P_e=0.91594$ at 0.2113 ms. The initially available phonons and calibrated idle heating permit a rise of at most 0.05423 under exchange alone. Seven auditable spin markers can also be paired with the phonon measurements to test the excitation-number difference. The few visible spin error bars favor high spin populations. `cheng_checks/digitization_notes.md` describes the image checks and timing sensitivity. `ion_audit.py` reproduces the more restrictive 21-marker frequency fit and reports the corrected early reading. The authors offer the underlying raw measurements on request in [their 2024 preprint, Sec. 5](https://doi.org/10.21203/rs.3.rs-4753072/v1).


## Reproduce the other experimental comparisons

Run these commands from [analysis/circuits](circuits/).

| Command | What it tests |
| --- | --- |
| `python microwave/flux_audit.py` | Fits the flux dependence of the Lu coupler from the static measurements. |
| `python microwave/cavity_route.py` | Compares direct qubit–photon creation with cavity-pair creation followed by exchange in the Lu transmission data. Both models use the same finite-probe protocol, with two frequency strips withheld. The plotting script reads the saved `microwave/cavity_route_maps.npz` directly. Redraw the paper figure with `python ../figures.py`. |
| `python microwave/charge_route.py` | Calculates the strength of a hypothetical charge drive at the zero-bias setting. The experiment did not measure such pickup. |
| `python koenig/koenig_check.py` | Locates the dressed sum-frequency transition from the 301 pump settings bundled in `koenig/koenig_contrast.csv`. Supply `--raw <dat-file>` to reconstruct the table from the authors' [4TU data deposit](https://doi.org/10.4121/0d0ef8aa-43d9-46ab-8afd-e02b76f2469a). |

The [literature notes](../notes/additional_literature.md) provide the extended comparisons and supporting formulas. The Lu map residuals are descriptive RMS errors in normalized transmission. The two pump amplitudes can interfere, so a crossing in that map cannot be partitioned into a counted fraction of events for each mechanism.

## Supporting calculations for Roth et al.

Run these commands from [analysis/circuits](circuits/) with Python, NumPy, SciPy, Matplotlib and threadpoolctl. PyMuPDF is needed only for extraction from a supplied PDF. Restrict BLAS to one thread for the small-matrix simulations.

| Command | Calculation |
| --- | --- |
| `python roth/roth_ratio.py` | Reads the 11 vector-marker coordinates, calculates the two parameter-free weak-drive slopes and adiabatic line, fits different windows, and writes the plotted rate comparison to `roth/roth_rates.pdf` and PNG. This is a supplementary figure. |
| `python roth/roth_ratio.py --source-pdf /path/to/Roth-accepted.pdf` | Repeats vector-marker extraction and sideband checks. The [methods](circuits/roth/roth_ratio_readme.md) give the publisher URL, archive snapshot and exact SHA-256 for the accepted PDF. |
| `python roth/roth_squeezing.py` | Evaluates the analytic signed drive matrix and dressed Duffing matrix elements, both bias scenarios, truncation checks, and the exchange-only counterexample. |
| `OPENBLAS_NUM_THREADS=1 python roth/roth_finite_drive.py` | Computes the avoided quasienergy gap at the two smallest experimental drive amplitudes for a number drive with and without the full additional squeezing term. The finite-amplitude test uses the full flux waveform at constant pulse envelope. |
| `OPENBLAS_NUM_THREADS=1 python roth/roth_charge_crosscheck.py` | Calculates an independent fixed-charge transmon cross-check for a diagonal-only and full Josephson drive, and repeats it at a second cutoff. |

The [matrix derivation](circuits/roth/derivation.md), [charge-basis interpretation](circuits/roth/roth_charge_crosscheck.md), and corresponding JSON files give signed amplitudes, units, convergence tests, and the calibration assumptions. Static circuit source notes and limits of the proposed NIST hardware are in [static spectroscopy notes](../notes/static_spectroscopy_notes.md).

