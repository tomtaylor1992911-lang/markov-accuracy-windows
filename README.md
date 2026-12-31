# Markov accuracy windows in finite quantum reservoirs

This code and data collection accompanies *Tolerance-dependent Markov accuracy windows in finite quantum reservoirs* by Xiaxia Cui, Renxin Yu, Qiang Tang, and Jau Tang. It contains the baseline calculations, the Round 2 transferability analysis, and the Round 3 fixed-horizon weak-coupling check.

[Version 1.1.1](https://github.com/tomtaylor1992911-lang/markov-accuracy-windows/tree/v1.1.1) includes the [baseline](https://github.com/tomtaylor1992911-lang/markov-accuracy-windows/tree/v1.0.1), the comparisons across states, spectra and mode grids, and the fixed-horizon weak-coupling check. The accompanying article and its review files are not part of this repository.

## Research question
For a specified initial state, error tolerance and Markov reference, which mechanism first ends the accuracy window, and can a sufficient window be evaluated from the known memory kernel and reference trajectory?

The calculation combines tolerance-resolved first crossings, a continuous reference with the same finite bandwidth, and a reference-defect bound. The finite Lorentzian reservoir is a quantitative benchmark. The analytical scalar construction applies to a convolution Volterra equation with a locally integrable kernel, a unique absolutely continuous solution normalized by `c(0)=1`, and the independently supplied survival-amplitude bound `|c(t)| <= 1`. The population comparison uses `P=|c|^2` and the specified exponential reference; it is not a general density-matrix or channel-error theorem.

For an excitation-conserving model with a vacuum bath, the same amplitude estimate yields a bound for arbitrary initial qubit states without an ancilla. The weak-coupling calculation uses a fixed even midpoint grid. The asymptotic first-exit result assumes nonzero detunings in opposite pairs with equal weights.

## Quick start

From the repository or extracted archive root, use Python 3.10 or newer and install the listed packages. A virtual environment is optional.

```bash
python -m pip install -r requirements.txt
python code/generate_figures.py --plot-only
python r3/weak_coupling_fixed_horizon.py
```

The plot command regenerates the baseline and Round 2 figures from the supplied data. The PDF previews are in `figures/`. The Round 3 command independently recomputes the five weak-coupling rows and replaces `r3/weak_coupling_fixed_horizon.csv`. It only requires NumPy and SciPy. The baseline and Round 2 code use NumPy and Matplotlib. The weak-coupling script was developed with assistance from OpenAI Codex (GPT-6). It uses SciPy for diagonalization and NumPy for the time evolution. The calculation can be run offline without an AI service.

For the five-row weak-coupling CSV, a check on Windows with CPython 3.13.14, NumPy 2.5.1 and SciPy 1.18.1 reproduced the archived bytes using single-threaded linear algebra. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS and MKL_NUM_THREADS to 1 before starting Python to repeat that check. Thread counts and math libraries can affect the last digits of the step-refinement difference.

## Data and full recomputation

- `data/reference_only_window_scan.csv` records the baseline observed and sufficient endpoints, including the 5% cases in Figure 3(d).
- `data/transferability_summary.csv` records the Round 2 cases in Table 1. `data/transferability_results.json` gives the corresponding time horizons and refinement checks.
- `r3/weak_coupling_fixed_horizon.csv` reports sampled population errors and reference bounds at fixed `W=16`, `Lambda=2`, `N_B=256` and `T=80` for an initially excited emitter in a vacuum bath. The fine time step is 0.00125. The zero-coupling coordinate is the first sample of a flat zero-error curve, and the error divided by coupling is left blank.
- [DATA_DICTIONARY.md](DATA_DICTIONARY.md) lists the remaining input and output fields.

To recompute the baseline and Round 2 datasets, run `python code/generate_figures.py --compute-only`, then run the plot command above. The full scan is more expensive and overwrites generated files in `data/`. Frequencies are expressed in units of `Lambda/2`, and times in units of `2/Lambda`. The randomized grid uses fixed seed 2026.

The analytical reference-defect inequalities give sufficient accuracy bounds. The recorded endpoints and finite-time maxima are numerical evaluations based on time sampling and, where specified, local refinement or quadrature. `SHA256SUMS.txt` records checksums for the original archive payload.

## Parameters and key values

The baseline numerical parameters are `hbar=1`, `Lambda=2`, `W=16`, `omega0=10`, `gamma=0.08`, and `N_B=256`. Frequencies use the unit `Lambda/2` and times use `2/Lambda`. The exact trajectory begins with an excited subsystem and vacuum reservoir.

| Quantity | Baseline value |
| --- | ---: |
| First 1% population-error crossing | 0.1427799476 |
| First 2% population-error crossing | 0.3508040008 |
| First 5% population-error crossing | 103.3874897 |
| Reference-defect sufficient 5% endpoint | 102.7756444 |
| Finite-grid rephasing scale | 100.5309649 |

The baseline scans use coupling ratios `gamma/Lambda = 0.01, 0.04, 0.10, 0.20` and tolerances `0.01, 0.02, 0.05, 0.10`. The initial scan uses 32, 64, 128 and 256 bath modes. The finite bandwidth is retained in the continuous reference.

## Numerical interpretation

The finite-mode Hamiltonian is solved through the spectral representation of the invariant single-excitation sector. The first sampled error-crossing bracket is refined using the analytic amplitude and bisection, with checks under time-grid halving. A continuous finite-band reference is approximated with Gauss-Legendre quadrature and compared against refined quadrature orders and uniform midpoint grids.

`reference_only_bound()` in `polish_analysis.py` uses bare detunings, coupling squares and the prescribed exponential reference. It does not diagonalize the Hamiltonian or evaluate the exact target amplitude. Exact trajectories are evaluated separately for validation and observed-crossing comparisons. The trajectory-dependent cutoff residual is a separate diagnostic and retains exact-trajectory inputs.

The analytical inequalities give sufficient error bounds. Their reported numerical endpoints use converged numerical quadrature, not interval-arithmetic enclosures. Sampled maxima and locally refined peak estimates do not provide strict error envelopes between sampling times. A bound exceeding a tolerance ends sufficient certification; it does not prove that the actual error has crossed the tolerance. These distinctions also apply when comparing the numerical endpoint with the observed first crossing.

## Figure map

| Manuscript figure | Output stem |
| --- | --- |
| Figure 1 | `finite_bath_markov_benchmark` |
| Figure 2 | `tolerance_transition` |
| Figure 3 | `prospective_certificate` |
| Figure 4 | `continuum_residual_benchmark` |
| Figure 5 | `transferability_overview` |
| Supplementary Figure S1 | `finite_bath_residual_diagnostic` |
| Supplementary Figure S2 | `cutoff_sensitivity` |
| Supplementary Figure S3 | `convergence_checks` |
| Supplementary Figure S4 | `short_time_scaling` |
| Supplementary Figure S5 | `bandwidth_and_channel_checks` |

`validity_window_scan` and `approximation_map` are additional generated diagnostic outputs. Source tables and column definitions are indexed in [DATA_DICTIONARY.md](DATA_DICTIONARY.md).

## Verification

Version 1.1.1 normalizes the LICENSE line endings and checksum across Windows and GitHub downloads. All numerical data, scripts and figures are unchanged from v1.1.0.

SHA256SUMS.txt lists the 56 files common to the repository and the compact reproducibility archive. Verify these files before regenerating results or figures. The repository also includes PNG and SVG exports, code documentation and Git settings.

## Attribution and licenses

Please cite the authors and manuscript title above. See [CITATION.cff](CITATION.cff) for citation metadata. The Python source and its documentation use the [MIT license](LICENSE). Numerical datasets and generated figures use [CC BY 4.0](LICENSE-DATA.md).
