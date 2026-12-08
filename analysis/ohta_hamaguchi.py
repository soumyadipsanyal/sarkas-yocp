"""Compare D* with the Ohta and Hamaguchi fit, Phys. Plasmas 7, 4506 (2000).

kappa = 2 (Tables I and III): D/(omega_E a^2) = 0.0131 (Gamma_m/Gamma - 1)^1.04 + 0.00385,
Gamma_m = 440.1, omega_E = 0.5315/sqrt(3) omega_p (a bcc lattice sum gives the same).
Uses Gamma_eff, not 20. Their runs had N = 300, so a few per cent is as close as it gets.
Needs results/vacf_<job>.csv from vacf.py.

Usage: python analysis/ohta_hamaguchi.py [input.yaml]
"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from check_temperature import temperature_summary
from common import DEFAULT_INPUT, load_params, results_path
from green_kubo import load_vacf, plateau, running_integral

FIT = {2.0: {"alpha": 0.0131, "beta": 1.04, "gamma": 0.00385, "gamma_m": 440.1, "sqrt3_wE_wp": 0.5315}}


def d_fit(gamma, kappa=2.0):
    """Ohta-Hamaguchi D* in units of a^2 omega_p."""
    c = FIT[kappa]
    d_e = c["alpha"] * (c["gamma_m"] / gamma - 1.0) ** c["beta"] + c["gamma"]
    return d_e * c["sqrt3_wE_wp"] / np.sqrt(3.0)


def einstein_ratio(kappa, n_cells=12):
    """omega_E/omega_p of a bcc Yukawa lattice, from a direct lattice sum."""
    b = (8.0 * np.pi / 3.0) ** (1.0 / 3.0)   # bcc cube edge in units of a (two ions per cube)
    r = np.arange(-n_cells, n_cells + 1)
    cube = np.stack(np.meshgrid(r, r, r, indexing="ij"), -1).reshape(-1, 3)
    R = np.linalg.norm(np.concatenate([cube, cube + 0.5]) * b, axis=1)
    R = R[R > 1e-9]
    return np.sqrt(kappa**2 * np.sum(np.exp(-kappa * R) / R) / 9.0)


def main(input_file):
    p = load_params(input_file)
    gamma_eff = temperature_summary(p)["gamma_eff"]
    t, z = load_vacf(p["job"])
    d = running_integral(t, z)
    mean, lo, hi = plateau(t, d)
    fit_eff = d_fit(gamma_eff, p["kappa"])
    print(f"omega_E/omega_p: table {FIT[p['kappa']]['sqrt3_wE_wp'] / np.sqrt(3):.4f}, "
          f"bcc lattice sum {einstein_ratio(p['kappa']):.4f}")
    print(f"Ohta-Hamaguchi D*: {d_fit(p['gamma'], p['kappa']):.5f} at Gamma = {p['gamma']:.2f}, "
          f"{fit_eff:.5f} at Gamma_eff = {gamma_eff:.3f}")
    print(f"This run: plateau {mean:.5f} (from {lo:.5f} to {hi:.5f}), {100 * (mean / fit_eff - 1):+.1f}% from the fit")

    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    ax.plot(t, d, lw=1.5, label="this run")
    ax.axhline(fit_eff, color="k", ls="--", lw=1, label=rf"Ohta–Hamaguchi fit, $\Gamma$ = {gamma_eff:.2f}")
    ax.set(xlabel=r"cut-off $t_{cut}\,\omega_p$", ylabel=r"$D^*(t_{cut})$")
    ax.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(results_path(f"d_vs_fit_{p['job']}.png"), dpi=150)
    print(f"Saved results/d_vs_fit_{p['job']}.png")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else DEFAULT_INPUT)