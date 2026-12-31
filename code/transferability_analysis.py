"""Transferability extensions for Round 2.

Extends the finite-reservoir accuracy-window framework along four axes:
1. Arbitrary initial qubit states (|e>, |+>, worst-case channel distance D_max)
   and the exact reference-only channel certificate B_max(t).
2. Diverse spectral densities: symmetric Lorentzian, Gaussian, 1D tight-binding
   chain (semicircular DOS with natural nonuniform cosine modes), and detuned
   Lorentzian (complex kernel with Lamb shift).
3. Nonuniform/disordered mode discretizations (jittered grid breaking periodic
   rephasing t_rec = 2*pi/Delta_omega).
4. Bandwidth W/Lambda variation, exact infinite-band Lorentzian comparison, and
   weak-coupling comparison of delta* with gamma * tau_mem for tested spectra.

All exact dynamics are cross-checked against dense Hermitian diagonalization
and Gauss-Legendre convergence; all reference-defect bounds use only the bare
spectral nodes/weights and prescribed Markov reference m(t) = exp(-a*t), with
time-step halving convergence checks.
"""
from __future__ import annotations

import csv
import json
import math
import time
from pathlib import Path
import numpy as np
from revision_numerics import star_spectrum

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
FIG = ROOT / "figures"
EVIDENCE = ROOT / "validation"
for folder in (DATA, FIG, EVIDENCE):
    folder.mkdir(parents=True, exist_ok=True)

WIDTH = 2.0
BANDWIDTH = 16.0
GAMMA_BASE = 0.08
N_BASE = 256
HORIZON = 125.0


def write_csv(name: str, headers: list[str], rows) -> None:
    with (DATA / name).open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(headers)
        w.writerows(rows)


def cumulative_trapz(y: np.ndarray, t: np.ndarray) -> np.ndarray:
    out = np.zeros_like(y, dtype=float)
    out[1:] = np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(t))
    return out


def first_crossing_interp(t: np.ndarray, values: np.ndarray, tol: float) -> float | None:
    hits = np.flatnonzero(values > tol)
    if not hits.size:
        return None
    j = int(hits[0])
    if j == 0:
        return 0.0
    return float(np.interp(tol, values[j - 1 : j + 1], t[j - 1 : j + 1]))


def optimize_maximum(fun, lo: float, hi: float) -> tuple[float, float]:
    phi = (math.sqrt(5.0) - 1.0) / 2.0
    x1 = hi - phi * (hi - lo)
    x2 = lo + phi * (hi - lo)
    y1, y2 = float(fun(x1)), float(fun(x2))
    for _ in range(65):
        if y1 < y2:
            lo = x1
            x1, y1 = x2, y2
            x2 = lo + phi * (hi - lo)
            y2 = float(fun(x2))
        else:
            hi = x2
            x2, y2 = x1, y1
            x1 = hi - phi * (hi - lo)
            y1 = float(fun(x1))
    mid = 0.5 * (lo + hi)
    return max([(x1, y1), (x2, y2), (mid, float(fun(mid)))], key=lambda p: p[1])


def spectral_density(name: str, delta: np.ndarray, gamma: float, width: float,
                     bandwidth: float, detuning_shift: float = 0.0) -> np.ndarray:
    """Spectral density J(omega_0 + delta) normalized to J(omega_0) = gamma / (2*pi)."""
    if name == "lorentzian":
        return (gamma / (2.0 * np.pi)) * (width ** 2) / (delta ** 2 + width ** 2)
    if name == "gaussian":
        sigma = width
        return (gamma / (2.0 * np.pi)) * np.exp(-0.5 * (delta / sigma) ** 2)
    if name == "semicircular":
        half_w = 0.5 * bandwidth
        arg = np.clip(1.0 - (delta / half_w) ** 2, 0.0, None)
        return (gamma / (2.0 * np.pi)) * np.sqrt(arg)
    if name == "detuned_lorentzian":
        # Peak centered at omega_c = omega_0 + detuning_shift, normalized so J(omega_0) = gamma/(2*pi).
        gamma0 = gamma * (1.0 + (detuning_shift / width) ** 2)
        return (gamma0 / (2.0 * np.pi)) * (width ** 2) / ((delta - detuning_shift) ** 2 + width ** 2)
    raise ValueError(f"Unknown spectral density: {name}")


def analytical_tau_mem(name: str, width: float, bandwidth: float, detuning_shift: float = 0.0) -> float:
    """Effective memory time tau_mem = -(2/gamma) * Re C_W'(0^+) for symmetric/detuned spectra."""
    if name == "lorentzian":
        if np.isinf(bandwidth):
            return 1.0 / width
        x = 0.5 * bandwidth / width
        return (2.0 / (np.pi * width)) * (math.atan(x) + 1.0 / x)
    if name == "gaussian":
        sigma = width
        if np.isinf(bandwidth):
            return math.sqrt(2.0 / np.pi) / sigma
        # High-order Gauss-Legendre integral of -J'(Delta)/Delta + 4*J(W/2)/W
        nodes, weights = np.polynomial.legendre.leggauss(256)
        hw = 0.5 * bandwidth
        d = nodes * hw
        w = weights * hw
        # -J'(d)/d = (gamma/(2*pi*sigma^2)) * exp(-d^2/(2*sigma^2))
        j_edge = (1.0 / (2.0 * np.pi)) * math.exp(-0.5 * (hw / sigma) ** 2)
        bulk = float(np.sum(w * (1.0 / (2.0 * np.pi * sigma ** 2)) * np.exp(-0.5 * (d / sigma) ** 2)))
        return 2.0 * (4.0 * j_edge / bandwidth + bulk)
    if name == "semicircular":
        return 2.0 / bandwidth
    if name == "detuned_lorentzian":
        # Infinite-band real part of -(2/gamma_eff) * C'(0^+):
        # C(t) = (gamma0*Lambda/2)*exp(-(Lambda + i*Delta_c)*t)
        # int_0^inf t C(t) dt = (gamma0*Lambda/2)/(Lambda+i*Delta_c)^2
        # = (gamma_eff/2) * (Lambda - i*Delta_c) / (Lambda^2 + Delta_c^2) ... wait:
        # gamma0 = gamma_eff*(1 + r^2), r = Delta_c/Lambda.
        # (gamma0*Lambda/2)/(Lambda+i*Delta_c)^2 = (gamma_eff/2)*(1+r^2)/(Lambda*(1+i*r)^2)
        # = (gamma_eff/(2*Lambda)) * (1 - i*r)/(1 + i*r) = (gamma_eff/(2*Lambda)) * ((1-r^2) - 2i*r)/(1+r^2)
        # Re part gives tau_mem_inf = (1/Lambda) * (1 - r^2)/(1 + r^2).
        r = detuning_shift / width
        return (1.0 - r * r) / (width * (1.0 + r * r))
    raise ValueError(name)


def bare_discrete_spectrum(spectrum: str, n: int, gamma: float, width: float = WIDTH,
                           bandwidth: float = BANDWIDTH, discretization: str = "uniform",
                           detuning_shift: float = 0.0, jitter_frac: float = 0.8,
                           seed: int = 2026) -> tuple[np.ndarray, np.ndarray]:
    """Return bare (detuning, g2) without diagonalization."""
    if discretization == "uniform":
        dw = bandwidth / n
        detuning = -0.5 * bandwidth + (np.arange(n) + 0.5) * dw
        weights = np.full(n, dw)
        g2 = spectral_density(spectrum, detuning, gamma, width, bandwidth, detuning_shift) * weights
        return detuning, g2
    if discretization == "gauss":
        nodes, weights = np.polynomial.legendre.leggauss(n)
        detuning = nodes * (0.5 * bandwidth)
        w = weights * (0.5 * bandwidth)
        g2 = spectral_density(spectrum, detuning, gamma, width, bandwidth, detuning_shift) * w
        return detuning, g2
    if discretization == "chain":
        # Exact eigenmodes of an N-site open 1D tight-binding chain coupled to site 1.
        # J_hop = W/4, g_0^2 = gamma*W/8 => continuum limit J_SC(Delta) = (gamma/2pi)*sqrt(1-(2*Delta/W)^2).
        if spectrum != "semicircular":
            raise ValueError("chain discretization is defined for semicircular tight-binding bath")
        k = np.arange(1, n + 1, dtype=float)
        theta = np.pi * k / (n + 1.0)
        # Order monotonically increasing from -W/2 to +W/2
        detuning = -0.5 * bandwidth * np.cos(theta)
        g2 = (gamma * bandwidth / (4.0 * (n + 1.0))) * (np.sin(theta) ** 2)
        return detuning, g2
    if discretization == "jittered":
        # Deterministic disordered perturbation of uniform grid using Voronoi partition weights.
        rng = np.random.default_rng(seed)
        dw = bandwidth / n
        base = -0.5 * bandwidth + (np.arange(n) + 0.5) * dw
        shifts = rng.uniform(-0.5 * jitter_frac * dw, 0.5 * jitter_frac * dw, size=n)
        detuning = np.sort(base + shifts)
        edges = np.empty(n + 1)
        edges[0] = -0.5 * bandwidth
        edges[-1] = 0.5 * bandwidth
        edges[1:-1] = 0.5 * (detuning[:-1] + detuning[1:])
        weights = np.diff(edges)
        g2 = spectral_density(spectrum, detuning, gamma, width, bandwidth, detuning_shift) * weights
        return detuning, g2
    raise ValueError(f"Unknown discretization: {discretization}")


class GeneralBath:
    """Exact single-excitation reservoir for arbitrary spectral density & discretization."""

    def __init__(self, spectrum: str, n: int, gamma: float = GAMMA_BASE,
                 width: float = WIDTH, bandwidth: float = BANDWIDTH,
                 discretization: str = "uniform", detuning_shift: float = 0.0,
                 jitter_frac: float = 0.8, seed: int = 2026):
        self.spectrum = spectrum
        self.n = int(n)
        self.gamma = float(gamma)
        self.width = float(width)
        self.bandwidth = float(bandwidth)
        self.discretization = discretization
        self.detuning_shift = float(detuning_shift)
        self.detuning, self.g2 = bare_discrete_spectrum(
            spectrum, n, gamma, width, bandwidth, discretization, detuning_shift, jitter_frac, seed
        )
        self.ev, self.wt = star_spectrum(self.detuning, self.g2)

    def amplitude(self, t: np.ndarray | float) -> np.ndarray:
        arr = np.atleast_1d(t).astype(float)
        c = np.empty(arr.size, dtype=complex)
        for start in range(0, arr.size, 1500):
            stop = min(start + 1500, arr.size)
            c[start:stop] = self.wt @ np.exp(-1j * self.ev[:, None] * arr[None, start:stop])
        return c

    def correlation(self, t: np.ndarray | float) -> np.ndarray:
        arr = np.atleast_1d(t).astype(float)
        corr = np.empty(arr.size, dtype=complex)
        for start in range(0, arr.size, 1500):
            stop = min(start + 1500, arr.size)
            corr[start:stop] = self.g2 @ np.exp(-1j * self.detuning[:, None] * arr[None, start:stop])
        return corr

    def dense_eigh_check(self, t_check: np.ndarray) -> float:
        h = np.diag(np.r_[0.0, self.detuning])
        g = np.sqrt(self.g2)
        h[0, 1:] = g
        h[1:, 0] = g
        ev, vecs = np.linalg.eigh(h)
        wt = np.abs(vecs[0]) ** 2
        direct = wt @ np.exp(-1j * ev[:, None] * t_check[None, :])
        star = self.amplitude(t_check)
        return float(np.max(np.abs(direct - star)))


def channel_trace_distance(c: np.ndarray, m: np.ndarray) -> dict[str, np.ndarray]:
    """Exact trace distances for |e>, |+>, and worst-case over all qubit states."""
    dp = np.abs(np.abs(c) ** 2 - np.abs(m) ** 2)
    dc = np.abs(c - m)
    d_plus = 0.5 * np.sqrt(dp * dp + dc * dc)
    A = dp * dp
    B = dc * dc
    d_max = np.where(B <= 2.0 * A, dp, B / (2.0 * np.sqrt(np.maximum(B - A, 1e-300))))
    return {"D_e": dp, "D_plus": d_plus, "D_max": d_max, "abs_dc": dc}


def reference_defect_certificate(detuning: np.ndarray, g2: np.ndarray,
                                 a: complex, t: np.ndarray) -> dict[str, np.ndarray]:
    """Reference-only certificate for complex Markov rate a = gamma/2 + i*delta_LS.

    Computes:
      d_m(t) = -a*exp(-a*t) + sum_k g_k^2 * (exp(-i*Delta_k*t) - exp(-a*t)) / (a - i*Delta_k)
      E_m(t) = int_0^t |d_m(s)| ds
      B_m(t) >= |P_N(t) - |m(t)|^2|        (|e> population/trace distance)
      B_plus(t) >= D_{|+>}(t)              (|+> coherent superposition)
      B_max(t) >= max_{rho_S(0)} D(t)      (worst-case channel trace distance)
    """
    m = np.exp(-a * t)
    abs_m = np.abs(m)
    d = (-a * m).astype(complex)
    denom = a - 1j * detuning
    small = np.abs(denom) < 1e-12
    for start in range(0, len(t), 1500):
        sl = slice(start, start + 1500)
        ts = t[sl]
        ms = m[sl]
        phase = np.exp(-1j * detuning[:, None] * ts[None, :])
        if np.any(small):
            kern = np.empty_like(phase)
            kern[~small] = (phase[~small] - ms[None, :]) / denom[~small, None]
            kern[small] = ts[None, :] * ms[None, :]
            d[sl] += g2 @ kern
        else:
            d[sl] += (g2 / denom) @ (phase - ms[None, :])
    E_m = cumulative_trapz(np.abs(d), t)
    E_eff = np.minimum(E_m, 1.0 + abs_m)
    L_m = np.maximum(0.0, abs_m - E_m)
    U_m = np.minimum(1.0, abs_m + E_m)
    B_m = np.maximum(U_m ** 2 - abs_m ** 2, abs_m ** 2 - L_m ** 2)
    B_plus = 0.5 * np.sqrt(B_m * B_m + E_eff * E_eff)
    A_bar = B_m * B_m
    B_bar = E_eff * E_eff
    B_max = np.where(B_bar <= 2.0 * A_bar, B_m, B_bar / (2.0 * np.sqrt(np.maximum(B_bar - A_bar, 1e-300))))
    return {
        "m": m,
        "abs_dm": np.abs(d),
        "E_m": E_m,
        "B_e": B_m,
        "B_plus": B_plus,
        "B_max": B_max,
    }


def exact_first_crossing(bath: GeneralBath, a: complex, t_grid: np.ndarray,
                         values: np.ndarray, tol: float, state_mode: str = "e") -> float | None:
    hits = np.flatnonzero(values > tol)
    if not hits.size:
        return None
    j = int(hits[0])
    if j == 0:
        return 0.0
    lo, hi = float(t_grid[j - 1]), float(t_grid[j])

    def eval_err(tt: float) -> float:
        c_val = bath.amplitude(tt)
        m_val = np.array([np.exp(-a * tt)])
        d = channel_trace_distance(c_val, m_val)
        return float(d[f"D_{state_mode}"][0])

    for _ in range(48):
        mid = 0.5 * (lo + hi)
        if eval_err(mid) > tol:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def infinite_band_lorentzian_pop(t: np.ndarray, gamma: float, width: float = WIDTH) -> np.ndarray:
    """Exact analytic survival probability P_inf(t) for W -> inf Lorentzian."""
    disc = width ** 2 - 2.0 * gamma * width
    if disc > 0:
        om = math.sqrt(disc)
        c = np.exp(-0.5 * width * t) * (np.cosh(0.5 * om * t) + (width / om) * np.sinh(0.5 * om * t))
    elif disc < 0:
        om = math.sqrt(-disc)
        c = np.exp(-0.5 * width * t) * (np.cos(0.5 * om * t) + (width / om) * np.sin(0.5 * om * t))
    else:
        c = np.exp(-0.5 * width * t) * (1.0 + 0.5 * width * t)
    return np.abs(c) ** 2


def compute_all() -> dict:
    t0_wall = time.perf_counter()
    summary: dict = {"seed_jitter": 2026, "jitter_frac": 0.8}

    t_coarse = np.linspace(0.0, HORIZON, 50001)  # dt = 0.0025
    t_fine = np.linspace(0.0, HORIZON, 100001)   # dt = 0.00125
    t_dense_check = np.linspace(0.0, HORIZON, 2001)
    t_cont = np.linspace(0.0, HORIZON, 25001)    # dt = 0.005

    # =========================================================================
    # 1. Arbitrary initial states & worst-case channel certificate (baseline Lorentzian)
    # =========================================================================
    print("[1/4] Computing arbitrary initial-state & channel certificates...", flush=True)
    channel_rows = []
    channel_summary = []
    for ratio in (0.01, 0.04, 0.10, 0.20):
        gamma = ratio * WIDTH
        a = 0.5 * gamma
        det, g2 = bare_discrete_spectrum("lorentzian", N_BASE, gamma, WIDTH, BANDWIDTH, "uniform")
        cert_c = reference_defect_certificate(det, g2, a, t_coarse)
        cert_f = reference_defect_certificate(det, g2, a, t_fine)
        bath = GeneralBath("lorentzian", N_BASE, gamma, WIDTH, BANDWIDTH, "uniform")
        c = bath.amplitude(t_coarse)
        dists = channel_trace_distance(c, cert_c["m"])
        # Validate inequalities
        viol_e = float(np.max(dists["D_e"] - cert_f["B_e"][::2]))
        viol_p = float(np.max(dists["D_plus"] - cert_f["B_plus"][::2]))
        viol_m = float(np.max(dists["D_max"] - cert_f["B_max"][::2]))
        if max(viol_e, viol_p, viol_m) > 1e-8:
            raise RuntimeError(f"Channel bound violation at ratio={ratio}: {viol_e}, {viol_p}, {viol_m}")
        rec = {
            "gamma_over_Lambda": ratio,
            "gamma": gamma,
            "max_violations": {"e": viol_e, "plus": viol_p, "max": viol_m},
            "step_diff_B_max": float(np.max(np.abs(cert_c["B_max"] - cert_f["B_max"][::2]))),
            "states": {},
        }
        for mode in ("e", "plus", "max"):
            rec["states"][mode] = {}
            for tol in (0.01, 0.02, 0.05, 0.10):
                t_obs = exact_first_crossing(bath, a, t_coarse, dists[f"D_{mode}"], tol, state_mode=mode)
                t_cert_c = first_crossing_interp(t_coarse, cert_c[f"B_{mode}"], tol)
                t_cert_f = first_crossing_interp(t_fine, cert_f[f"B_{mode}"], tol)
                diff = None if (t_cert_c is None or t_cert_f is None) else abs(t_cert_c - t_cert_f)
                rec["states"][mode][str(tol)] = {
                    "observed": t_obs,
                    "certified_fine": t_cert_f,
                    "certified_coarse": t_cert_c,
                    "step_diff": diff,
                }
                channel_rows.append([ratio, gamma, mode, tol, t_obs, t_cert_f, diff])
        channel_summary.append(rec)
        if ratio == 0.04:
            # Save baseline curves for plotting
            write_csv(
                "channel_baseline_curves.csv",
                ["time", "D_e", "D_plus", "D_max", "B_e", "B_plus", "B_max", "E_m"],
                zip(t_coarse, dists["D_e"], dists["D_plus"], dists["D_max"],
                    cert_f["B_e"][::2], cert_f["B_plus"][::2], cert_f["B_max"][::2], cert_f["E_m"][::2])
            )
    write_csv(
        "channel_certificate_scan.csv",
        ["gamma_over_Lambda", "gamma", "state_mode", "tolerance", "observed_exit",
         "certified_end", "step_refinement_diff"],
        channel_rows,
    )
    summary["channel_certificates"] = channel_summary

    # =========================================================================
    # 2. Diverse spectral densities & nonuniform discretizations (at gamma=0.08, N_B=256)
    # =========================================================================
    print("[2/4] Computing diverse spectral densities & nonuniform discretizations...", flush=True)
    # Define models (all with Markov rate gamma = 0.08 and N_B = 256)
    # Note: for detuned Lorentzian (Delta_c = 1.0, Lambda = 2.0), the infinite-band Lamb shift is
    # delta_LS = -gamma * Delta_c / (2*Lambda) = -0.02.
    # For semicircular tight-binding chain: use W = 16 -> t_bounce = 4*(257)/16 = 64.25,
    # tau_mem = 2/W = 0.125 (so gamma*tau_mem = 0.01); also include W = 8 (t_bounce = 128.5, tau_mem = 0.25,
    # gamma*tau_mem = 0.02) and gamma=0.16 at W=16? Even cleaner: keep gamma=0.08, W=16 for Lorentzian,
    # Gaussian (sigma=2), Jittered Lorentzian, Detuned Lorentzian (Delta_c=1), AND Semicircular 1D chain (W=16,
    # plus a matched-memory Semicircular 1D chain with W=4? Wait: at W=4, t_bounce = 257! At W=8, t_bounce=128.5;
    # at W=12, t_bounce=85.67, tau_mem=1/6=0.167, gamma*tau_mem=0.0133; at W=16, t_bounce=64.25, tau_mem=0.125,
    # gamma*tau_mem=0.01, so 1% exits early or near bounce while 5% exits cleanly at chain reflection ~64.5!).
    # Wait: let's test BOTH W=16 (same bandwidth as baseline!) and W=8 (for chain) so we see the exact numbers!
    cases = [
        {
            "id": "lorentzian_uniform",
            "label": "Lorentzian (uniform)",
            "spectrum": "lorentzian",
            "discretization": "uniform",
            "gamma": 0.08,
            "width": 2.0,
            "bandwidth": 16.0,
            "detuning_shift": 0.0,
            "markov_a": 0.04 + 0.0j,
            "pre_horizon": 80.0,
            "horizon": 125.0,
        },
        {
            "id": "lorentzian_jittered",
            "label": "Lorentzian (jittered)",
            "spectrum": "lorentzian",
            "discretization": "jittered",
            "gamma": 0.08,
            "width": 2.0,
            "bandwidth": 16.0,
            "detuning_shift": 0.0,
            "markov_a": 0.04 + 0.0j,
            "pre_horizon": 30.0,
            "horizon": 125.0,
        },
        {
            "id": "gaussian_uniform",
            "label": "Gaussian (uniform)",
            "spectrum": "gaussian",
            "discretization": "uniform",
            "gamma": 0.08,
            "width": 2.0,
            "bandwidth": 16.0,
            "detuning_shift": 0.0,
            "markov_a": 0.04 + 0.0j,
            "pre_horizon": 80.0,
            "horizon": 125.0,
        },
        {
            "id": "chain_semicircular_W16",
            "label": "1D chain semicircular (W=16)",
            "spectrum": "semicircular",
            "discretization": "chain",
            "gamma": 0.08,
            "width": 2.0,
            "bandwidth": 16.0,
            "detuning_shift": 0.0,
            "markov_a": 0.04 + 0.0j,
            "pre_horizon": 50.0,
            "horizon": 100.0,
        },
        {
            "id": "chain_semicircular_W8",
            "label": "1D chain semicircular (W=8, gamma=0.16)",
            "spectrum": "semicircular",
            "discretization": "chain",
            "gamma": 0.16,
            "width": 2.0,
            "bandwidth": 8.0,
            "detuning_shift": 0.0,
            "markov_a": 0.08 + 0.0j,
            "pre_horizon": 100.0,
            "horizon": 150.0,
        },
        {
            "id": "detuned_lorentzian_LS",
            "label": "Detuned Lorentzian (with Lamb shift)",
            "spectrum": "detuned_lorentzian",
            "discretization": "uniform",
            "gamma": 0.08,
            "width": 2.0,
            "bandwidth": 16.0,
            "detuning_shift": 1.0,
            "markov_a": 0.04 - 0.02j,  # exact infinite-band Lamb shift: -gamma*Delta_c/(2*Lambda)
            "pre_horizon": 80.0,
            "horizon": 125.0,
        },
        {
            "id": "detuned_lorentzian_noLS",
            "label": "Detuned Lorentzian (no Lamb shift)",
            "spectrum": "detuned_lorentzian",
            "discretization": "uniform",
            "gamma": 0.08,
            "width": 2.0,
            "bandwidth": 16.0,
            "detuning_shift": 1.0,
            "markov_a": 0.04 + 0.0j,
            "pre_horizon": 80.0,
            "horizon": 125.0,
        },
    ]

    model_results = []
    model_table_rows = []
    # Cache continuous references by (spectrum, gamma, width, bandwidth, detuning_shift)
    cont_cache: dict = {}

    for cfg in cases:
        cid = cfg["id"]
        H_max = cfg["horizon"]
        tc = np.linspace(0.0, H_max, int(round(H_max / 0.0025)) + 1)
        tf = np.linspace(0.0, H_max, int(round(H_max / 0.00125)) + 1)
        t_chk = np.linspace(0.0, H_max, 2001)

        bath = GeneralBath(
            cfg["spectrum"], N_BASE, cfg["gamma"], cfg["width"],
            cfg["bandwidth"], cfg["discretization"], cfg["detuning_shift"]
        )
        eigh_diff = bath.dense_eigh_check(t_chk)
        if eigh_diff > 1e-10:
            raise RuntimeError(f"Dense eigh check failed for {cid}: {eigh_diff}")

        key = (cfg["spectrum"], cfg["gamma"], cfg["width"], cfg["bandwidth"], cfg["detuning_shift"])
        if key not in cont_cache:
            ref1024 = GeneralBath(cfg["spectrum"], 1024, cfg["gamma"], cfg["width"],
                                  cfg["bandwidth"], "gauss", cfg["detuning_shift"])
            ref768 = GeneralBath(cfg["spectrum"], 768, cfg["gamma"], cfg["width"],
                                 cfg["bandwidth"], "gauss", cfg["detuning_shift"])
            cont_cache[key] = (ref1024, ref768)
        ref1024, ref768 = cont_cache[key]

        c_fin = bath.amplitude(tc)
        c_ref = ref1024.amplitude(tc)
        c_ref768 = ref768.amplitude(tc)
        quad_diff = float(np.max(np.abs(np.abs(c_ref) ** 2 - np.abs(c_ref768) ** 2)))

        a = cfg["markov_a"]
        m_c = np.exp(-a * tc)
        dist_fin = channel_trace_distance(c_fin, m_c)
        dist_ref = channel_trace_distance(c_ref, m_c)
        disc_err_e = np.abs(np.abs(c_fin) ** 2 - np.abs(c_ref) ** 2)
        disc_err_c = np.abs(c_fin - c_ref)

        # Reference-only certificate (bare spectrum only!)
        det, g2 = bare_discrete_spectrum(
            cfg["spectrum"], N_BASE, cfg["gamma"], cfg["width"],
            cfg["bandwidth"], cfg["discretization"], cfg["detuning_shift"]
        )
        cert_c = reference_defect_certificate(det, g2, a, tc)
        cert_f = reference_defect_certificate(det, g2, a, tf)

        viol_e = float(np.max(dist_fin["D_e"] - cert_f["B_e"][::2]))
        viol_p = float(np.max(dist_fin["D_plus"] - cert_f["B_plus"][::2]))
        viol_m = float(np.max(dist_fin["D_max"] - cert_f["B_max"][::2]))
        if max(viol_e, viol_p, viol_m) > 1e-8:
            raise RuntimeError(f"Bound violated for {cid}: {viol_e}, {viol_p}, {viol_m}")

        # Pre-horizon transient ceiling delta_W* (for |e> and D_max)
        pre_mask = tc <= cfg["pre_horizon"]
        j_e = int(np.argmax(dist_ref["D_e"][pre_mask]))
        peak_e, delta_star_e = optimize_maximum(
            lambda tt: float(channel_trace_distance(ref1024.amplitude(tt), np.array([np.exp(-a * tt)]))["D_e"][0]),
            float(tc[max(0, j_e - 1)]), float(tc[min(len(tc) - 1, j_e + 1)])
        )
        j_m = int(np.argmax(dist_ref["D_max"][pre_mask]))
        peak_m, delta_star_max = optimize_maximum(
            lambda tt: float(channel_trace_distance(ref1024.amplitude(tt), np.array([np.exp(-a * tt)]))["D_max"][0]),
            float(tc[max(0, j_m - 1)]), float(tc[min(len(tc) - 1, j_m + 1)])
        )
        eps_N_pre = float(np.max(disc_err_e[pre_mask]))

        # Crossings for |e>, |+>, D_max at 1%, 2%, 5%
        crossings = {}
        for mode in ("e", "plus", "max"):
            crossings[mode] = {}
            for tol in (0.01, 0.02, 0.05):
                t_obs = exact_first_crossing(bath, a, tc, dist_fin[f"D_{mode}"], tol, state_mode=mode)
                t_cert_f = first_crossing_interp(tf, cert_f[f"B_{mode}"], tol)
                t_cert_c = first_crossing_interp(tc, cert_c[f"B_{mode}"], tol)
                sdiff = None if (t_cert_f is None or t_cert_c is None) else abs(t_cert_f - t_cert_c)
                crossings[mode][str(tol)] = {
                    "observed": t_obs,
                    "certified": t_cert_f,
                    "step_diff": sdiff,
                }

        tau_mem = analytical_tau_mem(cfg["spectrum"], cfg["width"], cfg["bandwidth"], cfg["detuning_shift"])
        item = {
            "id": cid,
            "label": cfg["label"],
            "gamma": cfg["gamma"],
            "width": cfg["width"],
            "bandwidth": cfg["bandwidth"],
            "detuning_shift": cfg["detuning_shift"],
            "tau_mem": tau_mem,
            "gamma_tau_mem": cfg["gamma"] * tau_mem,
            "dense_eigh_diff": eigh_diff,
            "gauss768_1024_diff": quad_diff,
            "pre_horizon": cfg["pre_horizon"],
            "eps_N_pre_e": eps_N_pre,
            "delta_star_e": delta_star_e,
            "peak_time_e": peak_e,
            "delta_star_max": delta_star_max,
            "peak_time_max": peak_m,
            "max_violations": {"e": viol_e, "plus": viol_p, "max": viol_m},
            "crossings": crossings,
        }
        model_results.append(item)
        model_table_rows.append([
            cid, cfg["label"], cfg["gamma"], cfg["bandwidth"], tau_mem, cfg["gamma"] * tau_mem,
            delta_star_e, delta_star_max, eps_N_pre,
            crossings["e"]["0.01"]["observed"], crossings["e"]["0.01"]["certified"],
            crossings["e"]["0.05"]["observed"], crossings["e"]["0.05"]["certified"],
            crossings["plus"]["0.05"]["observed"], crossings["plus"]["0.05"]["certified"],
            crossings["max"]["0.05"]["observed"], crossings["max"]["0.05"]["certified"],
        ])
        # Save downsampled curves (every 2 steps -> dt=0.005) for plotting
        sl = slice(None, None, 2)
        write_csv(
            f"transfer_{cid}.csv",
            ["time", "D_e", "D_plus", "D_max", "D_ref_e", "D_ref_plus", "D_ref_max",
             "disc_err_e", "disc_err_c", "B_e", "B_plus", "B_max"],
            zip(tc[sl], dist_fin["D_e"][sl], dist_fin["D_plus"][sl], dist_fin["D_max"][sl],
                dist_ref["D_e"][sl], dist_ref["D_plus"][sl], dist_ref["D_max"][sl],
                disc_err_e[sl], disc_err_c[sl],
                cert_f["B_e"][::4], cert_f["B_plus"][::4], cert_f["B_max"][::4])
        )
        print(
            f"  {cid:26s}: delta*_e={delta_star_e:.5f}, "
            f"t_0.05(e)={crossings['e']['0.05']['observed']} [cert {crossings['e']['0.05']['certified']}], "
            f"t_0.05(+)={crossings['plus']['0.05']['observed']} [cert {crossings['plus']['0.05']['certified']}], "
            f"t_0.05(max)={crossings['max']['0.05']['observed']} [cert {crossings['max']['0.05']['certified']}]",
            flush=True,
        )

    write_csv(
        "transferability_summary.csv",
        ["id", "label", "gamma", "bandwidth", "tau_mem", "gamma_tau_mem",
         "delta_star_e", "delta_star_max", "eps_N_pre_e",
         "obs_e_001", "cert_e_001", "obs_e_005", "cert_e_005",
         "obs_plus_005", "cert_plus_005", "obs_max_005", "cert_max_005"],
        model_table_rows,
    )
    summary["models"] = model_results

    # =========================================================================
    # 3. Bandwidth W/Lambda scan & exact infinite-band comparison (Lorentzian)
    # =========================================================================
    print("[3/4] Computing bandwidth W/Lambda scan & exact infinite-band comparison...", flush=True)
    bw_rows = []
    t_bw = np.linspace(0.0, 20.0, 8001)
    for ratio in (0.01, 0.04, 0.10, 0.20):
        gamma = ratio * WIDTH
        pm = np.exp(-gamma * t_bw)
        p_inf = infinite_band_lorentzian_pop(t_bw, gamma, WIDTH)
        err_inf = np.abs(p_inf - pm)
        j_inf = int(np.argmax(err_inf))
        peak_inf, dstar_inf = optimize_maximum(
            lambda tt: float(abs(infinite_band_lorentzian_pop(np.array([tt]), gamma, WIDTH)[0] - math.exp(-gamma * tt))),
            float(t_bw[max(0, j_inf - 1)]), float(t_bw[min(len(t_bw) - 1, j_inf + 1)])
        )
        bw_rows.append([ratio, gamma, "inf", analytical_tau_mem("lorentzian", WIDTH, np.inf),
                        gamma * analytical_tau_mem("lorentzian", WIDTH, np.inf),
                        peak_inf, dstar_inf, 0.0, 0.0])
        for bw_ratio in (4.0, 8.0, 16.0, 32.0):
            W = bw_ratio * WIDTH
            # Use 1024-node Gauss-Legendre on [-W/2, W/2], checked against 768
            ref1024 = GeneralBath("lorentzian", 1024, gamma, WIDTH, W, "gauss")
            ref768 = GeneralBath("lorentzian", 768, gamma, WIDTH, W, "gauss")
            pw = np.abs(ref1024.amplitude(t_bw)) ** 2
            pw768 = np.abs(ref768.amplitude(t_bw)) ** 2
            qdiff = float(np.max(np.abs(pw - pw768)))
            err_w = np.abs(pw - pm)
            trunc_err = float(np.max(np.abs(pw - p_inf)))
            jw = int(np.argmax(err_w))
            peak_w, dstar_w = optimize_maximum(
                lambda tt: float(abs(abs(ref1024.amplitude(tt)[0]) ** 2 - math.exp(-gamma * tt))),
                float(t_bw[max(0, jw - 1)]), float(t_bw[min(len(t_bw) - 1, jw + 1)])
            )
            tau_m = analytical_tau_mem("lorentzian", WIDTH, W)
            bw_rows.append([ratio, gamma, bw_ratio, tau_m, gamma * tau_m,
                            peak_w, dstar_w, trunc_err, qdiff])
    write_csv(
        "bandwidth_scan.csv",
        ["gamma_over_Lambda", "gamma", "W_over_Lambda", "tau_mem", "gamma_tau_mem",
         "peak_time", "delta_star", "max_band_truncation_error_0_20", "gauss768_1024_diff"],
        bw_rows,
    )
    summary["bandwidth_scan"] = [
        dict(zip(["gamma_over_Lambda", "gamma", "W_over_Lambda", "tau_mem", "gamma_tau_mem",
                  "peak_time", "delta_star", "band_truncation_error", "quad_diff"], row))
        for row in bw_rows
    ]

    # =========================================================================
    # 4. Weak-coupling ceiling comparison against eta = gamma * tau_mem
    # =========================================================================
    print("[4/4] Computing the weak-coupling ceiling comparison...", flush=True)
    etas = np.geomspace(0.002, 0.25, 16)
    scaling_rows = []
    t_sc = np.linspace(0.0, 25.0, 5001)
    # Four continuous spectra:
    # (a) Infinite-band Lorentzian (analytic)
    # (b) Finite-band Lorentzian (W/Lambda = 8)
    # (c) Gaussian (sigma = 2, W = 16)
    # (d) Semicircular 1D chain continuum (W = 16)
    for eta in etas:
        # Infinite-band Lorentzian: tau_mem = 1/WIDTH = 0.5 -> gamma = eta / tau_mem
        tau_inf = analytical_tau_mem("lorentzian", WIDTH, np.inf)
        g_inf = eta / tau_inf
        pm = np.exp(-g_inf * t_sc)
        err = np.abs(infinite_band_lorentzian_pop(t_sc, g_inf, WIDTH) - pm)
        j = int(np.argmax(err))
        _, dstar = optimize_maximum(
            lambda tt: float(abs(infinite_band_lorentzian_pop(np.array([tt]), g_inf, WIDTH)[0] - math.exp(-g_inf * tt))),
            float(t_sc[max(0, j - 1)]), float(t_sc[min(len(t_sc) - 1, j + 1)])
        )
        scaling_rows.append(["lorentzian_inf", eta, g_inf, tau_inf, dstar, dstar / eta])

        for sname, bw in [("lorentzian", 16.0), ("gaussian", 16.0), ("semicircular", 16.0)]:
            tau_m = analytical_tau_mem(sname, WIDTH, bw)
            g = eta / tau_m
            ref = GeneralBath(sname, 768, g, WIDTH, bw, "gauss")
            pw = np.abs(ref.amplitude(t_sc)) ** 2
            pm = np.exp(-g * t_sc)
            err = np.abs(pw - pm)
            j = int(np.argmax(err))
            _, dstar = optimize_maximum(
                lambda tt: float(abs(abs(ref.amplitude(tt)[0]) ** 2 - math.exp(-g * tt))),
                float(t_sc[max(0, j - 1)]), float(t_sc[min(len(t_sc) - 1, j + 1)])
            )
            scaling_rows.append([sname, eta, g, tau_m, dstar, dstar / eta])

    write_csv(
        "universal_ceiling_scaling.csv",
        ["spectrum", "eta_gamma_tau_mem", "gamma", "tau_mem", "delta_star", "delta_star_over_eta"],
        scaling_rows,
    )
    summary["universal_scaling_min_eta_ratios"] = {
        s: float(next(r[5] for r in scaling_rows if r[0] == s))
        for s in ("lorentzian_inf", "lorentzian", "gaussian", "semicircular")
    }
    summary["universal_scaling_eta_004"] = {
        s: float(min((r for r in scaling_rows if r[0] == s), key=lambda r: abs(r[1] - 0.04))[4])
        for s in ("lorentzian_inf", "lorentzian", "gaussian", "semicircular")
    }

    # Also save high-resolution short-time correlation data for Fig. 1(a) inset (0 <= t <= 3)
    t_inset = np.linspace(0.0, 3.0, 1201)
    b32 = GeneralBath("lorentzian", 32, GAMMA_BASE, WIDTH, BANDWIDTH, "uniform")
    b256 = GeneralBath("lorentzian", 256, GAMMA_BASE, WIDTH, BANDWIDTH, "uniform")
    bref = GeneralBath("lorentzian", 1024, GAMMA_BASE, WIDTH, BANDWIDTH, "gauss")
    c32 = b32.correlation(t_inset)
    c256 = b256.correlation(t_inset)
    cref = bref.correlation(t_inset)
    write_csv(
        "fig1_inset_correlation.csv",
        ["time", "corr_N32", "corr_N256", "corr_W", "lorentzian_envelope"],
        zip(t_inset, np.abs(c32 / c32[0]), np.abs(c256 / c256[0]),
            np.abs(cref / cref[0]), np.exp(-WIDTH * t_inset))
    )

    summary["walltime_seconds"] = time.perf_counter() - t0_wall
    (DATA / "transferability_results.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    (EVIDENCE / "transferability_results.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Transferability suite complete in {summary['walltime_seconds']:.2f}s!", flush=True)
    return summary


if __name__ == "__main__":
    compute_all()
