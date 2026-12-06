"""Compare D* with the fit of Ohta and Hamaguchi, Phys. Plasmas 7, 4506 (2000).

Their fit (Table III), for kappa = 2:
    D / (omega_E a^2) = alpha (T* - 1)^beta + gamma,   T* = T/T_m = Gamma_m/Gamma,
    alpha = 0.0131, beta = 1.04, gamma = 0.00385, and Gamma_m = 440.1 (their Table I).
Units. They divide D by omega_E a^2, with omega_E the Einstein frequency of the fcc lattice.
Their Table I lists sqrt(3) omega_E/omega_p = 0.5315 at kappa = 2, so omega_E = 0.3069 omega_p;
multiplying by that ratio gives D* = D/(a^2 omega_p), the units used here.

einstein_ratio() recomputes omega_E/omega_p from a lattice sum as a check. It uses bcc (they say
fcc and bcc differ by less than 1%). For a Yukawa potential, Laplacian(phi) = kappa_D^2 phi away
from r = 0, so omega_E^2 = (1/3m) sum_j Laplacian(phi)(R_j), which in units of omega_p^2 is
(kappa^2/9) * sum_j a e^{-kappa R_j/a} / R_j.

Use Gamma_eff from the production temperature, not 20: a 1% error in T moves D by about 1.1%.
Their data use N = 300 particles, and they note that D depends on N at a level comparable to
their other errors, so agreement within a few per cent is good.

Needs results/vacf_<job>.csv from vacf.py.
Usage, from the repository folder: python analysis/ohta_hamaguchi.py [input file]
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