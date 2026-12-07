"""Choose the Green-Kubo cut-off automatically with the Madras-Sokal window.

Normalised autocorrelation rho(t) = Z(t)/Z(0) and its running integral tau(t) = integral_0^t rho.
Rule (Madras and Sokal, J. Stat. Phys. 50, 109 (1988), Appendix C; Sokal's 1996 lecture notes):
stop at the smallest window W with W >= c * tau(W), for a window factor c of about 4 to 10. Once
rho has decayed, tau(W) stops growing while W keeps growing, so the rule stops a few correlation
times out: late enough that an exponential tail is negligible, early enough to skip the noise.

In Monte Carlo time, which is discrete, tau_int(M) = 1/2 + sum_{t=1}^{M} rho(t) and the rule reads
M >= c * tau_int(M). Here time is continuous, so the sum becomes the integral.

Expect it to stop too early here. The rule assumes roughly exponential decay; when rho has a slow
tail it underestimates (Li, Madras and Sokal 1995 show this for the pivot algorithm), and the
velocity autocorrelation has a long, small, positive tail.

Needs results/vacf_<job>.csv from vacf.py.
Usage, from the repository folder: python analysis/windowing.py [input file]
"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid

from common import DEFAULT_INPUT, load_params, results_path
from green_kubo import load_vacf, plateau, running_integral

WINDOW_FACTORS = [4, 6, 8, 10]


def window_index(t, z, c):
    """Index of the smallest t > 0 with t >= c * tau(t)."""
    tau = cumulative_trapezoid(z / z[0], t, initial=0.0)
    ok = np.nonzero((t > 0) & (t >= c * tau))[0]
    return ok[0] if ok.size else len(t) - 1


def main(input_file):
    p = load_params(input_file)
    t, z = load_vacf(p["job"])
    d = running_integral(t, z)
    mean, _, _ = plateau(t, d)
    print(f"Plateau (mean over 100 <= t_cut <= 200): {mean:.5f}")
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    ax.plot(t, d, lw=1.5, color="0.3")
    for c in WINDOW_FACTORS:
        k = window_index(t, z, c)
        print(f"c = {c:>2}: t_W = {t[k]:5.1f}/omega_p, D* = {d[k]:.5f} ({100 * (d[k] / mean - 1):+.1f}% from the plateau)")
        ax.plot(t[k], d[k], "o", ms=7, label=rf"$c$ = {c}: $t_W$ = {t[k]:.0f}")
    ax.set(xlabel=r"cut-off $t_{cut}\,\omega_p$", ylabel=r"$D^*(t_{cut})$", title="Madras–Sokal window")
    ax.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(results_path(f"windowing_{p['job']}.png"), dpi=150)
    print(f"Saved results/windowing_{p['job']}.png")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else DEFAULT_INPUT)