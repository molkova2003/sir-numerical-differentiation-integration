# Numerical Differentiation and Integration in SIR Epidemic Modeling

**Daria Molkova | Graduate Numerical Analysis | December 2026**

How accurately can numerical derivatives and integrals recover the dynamics of an epidemic from discrete, noisy observations?

This project extends my [epidemic final-size modeling project](https://github.com/molkova2003/epidemic_model_numerical_analysis), which focused on nonlinear root-finding and iterative convergence. Here, finite-difference and quadrature methods are implemented directly in Python to recover SIR model parameters, estimate the epidemic peak, quantify cumulative infections, and investigate the trade-off between measurement noise and truncation error.

## Results

| Experiment | Finding |
|---|---|
| Midpoint and endpoint differentiation | Error ratios near 4 when doubling small step sizes, consistent with second-order accuracy |
| Composite Simpson's rule | Error ratios near 16 at the smallest step sizes, consistent with fourth-order accuracy |
| Parameter recovery | Maximum tested relative error for the basic reproduction number: 0.0083% |
| Simulated epidemic peak | Estimated at day 55.625, with susceptible fraction 0.40045 (theoretical value: 0.4) |
| Noisy differentiation | Minimum observed RMS error at a 3-day interval: 6,990.50 cases/day |
| Theoretical step-size estimate | Approximately 3.57 days from a noise-plus-truncation error bound |
| Noisy integration | Lowest observed relative error: 0.0992% at a 4-day interval |

![RMS differentiation error versus step size, for the clean and noisy simulated data](results/rms_errors_loglog.png)

For clean observations, finer sampling improved derivative estimates. For noisy observations, decreasing the step size amplified measurement error, producing a nonmonotonic error curve. Integration was less sensitive to measurement noise at moderate step sizes, but coarse sampling reduced accuracy.

[Read the full project report (PDF)](SIR_Numerical_Analysis_Report.pdf) · [Derivative approximations (PDF)](results/derivative_approximations.pdf) · [Parameter estimates](results/parameter_estimates.csv) · [Noisy differentiation results](results/noisy_diff_table.csv)

## Methods

- Three-point centered differences for interior first derivatives and one-sided three-point formulas for endpoints.
- Composite Simpson's rule for cumulative infection incidence and infectious person-days.
- Five-point finite differences for the third derivative, used to estimate the theoretical optimal step size.
- Empirical accuracy studies over multiple grid spacings, using the ODEs to evaluate reference derivatives.

The differentiation and integration formulas are implemented in `methods.py`, without using built-in numerical differentiation or quadrature routines. The noisy differentiation experiment compares observed RMS errors with the theoretical bound $e(h) = \delta/h + Mh^2/6$ and its minimizer $h^*=(3\delta/M)^{1/3}$.

## Data

The study uses two instructor-provided **synthetic** time series for a hypothetical SIR epidemic, with basic reproduction number 2.5 and an infectious period of 7 days:

- `data/sir_simulation.csv`: 513 observations of susceptible, infectious, and recovered population fractions over 128 days, sampled every 0.25 days.
- `data/reported_active_cases.csv`: 129 daily synthetic active-case counts with simulated measurement noise.

These are not actual patient records or real Georgia surveillance data. The supplied `read_and_plot_data.py` module provides data loading and introductory plotting functions; the numerical methods and experiment pipeline are in `methods.py` and `main.py`.

## Repository structure

| Path | Description |
|---|---|
| `methods.py` | Finite differences, Simpson's quadrature, subsampling, and uniform-spacing check |
| `main.py` | Accuracy studies, parameter recovery, noise analysis, and figures |
| `read_and_plot_data.py` | Course-provided data loading and plotting helper |
| `data/` | Course-provided synthetic input files |
| `results/` | Original experiment CSV tables and figures |
| `SIR_Numerical_Analysis_Report.pdf` | Completed project paper |
| `requirements.txt` | Python dependencies |

## Run the experiments

From the repository root, create a Python environment and install the dependencies:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python main.py
```

Close each displayed plot to continue. The script saves tables and figures in `results/`, replacing its existing output files. For non-interactive execution on macOS or Linux:

```bash
MPLBACKEND=Agg python main.py
```

The original work used Python 3.14; the package was also checked with Python 3.12. The code assumes the original equally spaced data grids.

## Scope and limitations

Results are for the specified simulated SIR model and a particular noisy time series, not a forecast of a real epidemic. The best step size depends on the signal, measurement noise, and error metric. The clean-data error ratios approximate the asymptotic orders at sufficiently small step sizes and need not hold at coarse spacings.

## Credits

This is a graduate course project. The instructor supplied the synthetic data and the introductory loading/plotting helper. The course assignment handout is not included. See the paper for mathematical references and the full experimental discussion.
