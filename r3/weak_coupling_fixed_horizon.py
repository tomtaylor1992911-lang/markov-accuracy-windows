"""Reproduce the fixed-horizon population errors in the finite Lorentzian bath.

Run with Python, NumPy and SciPy. The script writes weak_coupling_fixed_horizon.csv
beside itself. The emitter begins in its excited state and the bath in vacuum.
Frequencies use the baseline unit Lambda/2 and times use 2/Lambda.
The maxima are sampled estimates. The first maximizing sample is reported;
for zero coupling every point maximizes the zero error and zero bound.
"""

import csv
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.linalg import eigh


WIDTH = 2.0
BANDWIDTH = 16.0
MODES = 256
HORIZON = 80.0
STEP = 0.00125
COUPLING_RATIOS = (0.01, 0.001, 0.0001, 0.00001, 0.0)
BLOCK_SIZE = 1500
OUTPUT_PATH = Path(__file__).with_name("weak_coupling_fixed_horizon.csv")


def population_error(t, detuning, squared_couplings, gamma):
    """Exact finite-bath population minus the prescribed Markov population."""
    couplings = np.sqrt(squared_couplings)
    hamiltonian = np.diag(np.r_[0.0, detuning])
    hamiltonian[0, 1:] = couplings
    hamiltonian[1:, 0] = couplings
    eigenvalues, eigenvectors = eigh(hamiltonian)
    weights = np.abs(eigenvectors[0]) ** 2

    # Evaluate c(t)-1 and P_M(t)-1 directly to limit cancellation at small gamma.
    amplitude_change = np.empty(t.shape, dtype=complex)
    for start in range(0, t.size, BLOCK_SIZE):
        block = slice(start, start + BLOCK_SIZE)
        phase = -1j * eigenvalues[:, None] * t[block]
        amplitude_change[block] = weights @ np.expm1(phase)
    population_change = 2 * amplitude_change.real + np.abs(amplitude_change) ** 2
    return np.abs(population_change - np.expm1(-gamma * t))


def reference_bound(t, detuning, squared_couplings, gamma):
    """Population error upper bound evaluated by composite trapezoid quadrature."""
    rate = gamma / 2
    markov = np.exp(-rate * t)
    coefficients = squared_couplings / (rate - 1j * detuning)
    defect = -(rate + coefficients.sum()) * markov.astype(complex)
    for start in range(0, t.size, BLOCK_SIZE):
        block = slice(start, start + BLOCK_SIZE)
        phase = -1j * detuning[:, None] * t[block]
        defect[block] += coefficients @ np.exp(phase)

    integrated_defect = cumulative_trapezoid(np.abs(defect), t, initial=0.0)
    upper = np.minimum(1.0, markov + integrated_defect)
    lower = np.maximum(0.0, markov - integrated_defect)
    return np.maximum(upper ** 2 - markov ** 2, markov ** 2 - lower ** 2)


def first_order_coefficient(t, detuning, coupling_shape):
    """Weak-coupling coefficient of the signed population error at fixed t."""
    factor = coupling_shape / detuning ** 2
    coefficient = np.empty(t.shape)
    for start in range(0, t.size, BLOCK_SIZE):
        block = slice(start, start + BLOCK_SIZE)
        phase = 0.5 * detuning[:, None] * t[block]
        coefficient[block] = t[block] - 4 * (factor @ np.sin(phase) ** 2)
    return coefficient


def main():
    spacing = BANDWIDTH / MODES
    detuning = -BANDWIDTH / 2 + (np.arange(MODES) + 0.5) * spacing
    coupling_shape = spacing * WIDTH ** 2 / (2 * np.pi * (detuning ** 2 + WIDTH ** 2))
    time = np.linspace(0.0, HORIZON, round(HORIZON / STEP) + 1)
    coefficient_max = np.max(np.abs(first_order_coefficient(time, detuning, coupling_shape)))

    columns = (
        "gamma_over_lambda", "gamma", "horizon", "fine_step",
        "sampled_max_error", "time_of_sampled_max_error", "sampled_max_error_over_gamma",
        "sampled_max_first_order_error", "sampled_max_reference_bound",
        "time_of_sampled_max_bound", "error_max_change_from_double_step",
    )
    with OUTPUT_PATH.open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(columns)
        for ratio in COUPLING_RATIOS:
            gamma = ratio * WIDTH
            squared_couplings = gamma * coupling_shape
            error = population_error(time, detuning, squared_couplings, gamma)
            bound = reference_bound(time, detuning, squared_couplings, gamma)
            error_index = np.argmax(error)
            bound_index = np.argmax(bound)
            error_max = error[error_index]
            row = (
                ratio, gamma, HORIZON, STEP, error_max, time[error_index],
                error_max / gamma if gamma else None,
                gamma * coefficient_max, bound[bound_index], time[bound_index],
                error_max - np.max(error[::2]),
            )
            writer.writerow([f"{value:.12g}" if value is not None else "" for value in row])
    print(OUTPUT_PATH)


if __name__ == "__main__":
    main()
