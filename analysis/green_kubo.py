"""Green-Kubo running integral for the self-diffusion coefficient.

D = (1/3) * integral from 0 to infinity of Z(t) dt; the 1/3 averages over x, y and z. With
velocities in a*omega_p and time in 1/omega_p this gives D* = D/(a^2 omega_p) directly.

The integral has to stop somewhere. Plotting it against the cut-off t_cut (the running integral)
shows the choice: it rises while Z(t) is large, levels off once Z has decayed, and after that
only adds noise. The plateau is taken as the mean over 100 <= t_cut <= 200. The integral uses
the trapezoidal rule on the 0.2/omega_p grid of the saved Z.

Needs results/vacf_<job>.csv from vacf.py.
Usage, from the repository folder: python analysis/green_kubo.py [input file]
"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid

from common import DEFAULT_INPUT, load_params, results_path


def load_vacf(job):
    """t (in 1/omega_p) and Z(t) saved by vacf.py."""
    data = np.loadtxt(results_path(f"vacf_{job}.csv"), delimiter=",", skiprows=1)
    return data[:, 0], data[:, 1]


def running_integral(t, z):
    """D*(t_cut) for every t_cut on the grid of t."""
    return cumulative_trapezoid(z, t, initial=0.0) / 3.0


def plateau(t, d, t_from=100.0, t_to=200.0):
    """Mean, minimum and maximum of D*(t_cut) for t_from <= t_cut <= t_to."""
    sel = (t >= t_from - 1e-9) & (t <= t_to + 1e-9)
    return d[sel].mean(), d[sel].min(), d[sel].max()


def main(input_file):
    p = load_params(input_file)
    t, z = load_vacf(p["job"])
    d = running_integral(t, z)
    for tc in [10, 20, 40, 60, 100, 150, 200]:
        print(f"D*(t_cut = {tc:>3}) = {d[np.argmin(abs(t - tc))]:.5f}")
    mean, lo, hi = plateau(t, d)
    print(f"Plateau, mean over 100 <= t_cut <= 200: {mean:.5f} (from {lo:.5f} to {hi:.5f})")

    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    ax.plot(t, d, lw=1.5)
    ax.set(xlabel=r"cut-off $t_{cut}\,\omega_p$", ylabel=r"$D^*(t_{cut})$", title="Green–Kubo running integral")
    fig.tight_layout()
    fig.savefig(results_path(f"d_running_{p['job']}.png"), dpi=150)
    print(f"Saved results/d_running_{p['job']}.png")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else DEFAULT_INPUT)
