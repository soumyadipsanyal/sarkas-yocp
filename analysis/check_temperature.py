"""Temperature during equilibration and production.

Equilibration. The uniform random start puts some ions very close together; as they fly apart,
potential energy turns into kinetic energy and T jumps (disorder-induced heating). The Berendsen
thermostat only switches on at step 50, so the jump is visible before the thermostat pulls T back.

Production. The thermostat is off, so T fluctuates around its own mean. The paper's test
(Silvestri, Johnson and Murillo 2025, Eq. 25) asks for the average of |T/T_d - 1| to be below 1%.
A tiny drift in total energy confirms the time step. Gamma_eff = Gamma / <T/T_d> is the coupling
the run actually simulated.

Usage, from the repository folder: python analysis/check_temperature.py [input file]
"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common import DEFAULT_INPUT, load_energy, load_params, results_path


def temperature_summary(p):
    """Numbers describing the temperature in both phases (T in units of the target T_d).

    peak, t_peak   highest T/T_d during equilibration, and when (in 1/omega_p)
    t_back         first time after the peak with |T/T_d - 1| < 0.05
    final_eq       T/T_d at the end of equilibration
    mean, std      mean and standard deviation of T/T_d in production
    mean_abs_dev   mean of |T/T_d - 1| in production (the paper's Eq. 25)
    drift          (last - first) / |mean| of the total energy in production
    gamma_eff      Gamma / mean
    """
    te, eq = load_energy(p, "Equilibration")
    _, pr = load_energy(p, "Production")
    Te = eq["Temperature"].to_numpy() / p["T"]
    Tp = pr["Temperature"].to_numpy() / p["T"]
    E = pr["Total Energy"].to_numpy()
    k = int(np.argmax(Te))
    after = (te > te[k]) & (np.abs(Te - 1.0) < 0.05)
    return {"peak": Te[k], "t_peak": te[k], "t_back": te[after][0], "final_eq": Te[-1],
            "mean": Tp.mean(), "std": Tp.std(), "mean_abs_dev": np.abs(Tp - 1.0).mean(),
            "drift": (E[-1] - E[0]) / abs(E.mean()), "gamma_eff": p["gamma"] / Tp.mean()}


def main(input_file):
    p = load_params(input_file)
    s = temperature_summary(p)
    print(f"Gamma = {p['gamma']:.3f}, kappa = {p['kappa']}, a = {p['a']:.6e} cm, omega_p = {p['wp']:.6e} 1/s")
    print(f"Equilibration: peak T/T_d = {s['peak']:.3f} at t = {s['t_peak']:.2f}/omega_p, "
          f"back within 5% at t = {s['t_back']:.2f}/omega_p, final T/T_d = {s['final_eq']:.4f}")
    print(f"Production: mean T/T_d = {s['mean']:.4f}, std = {s['std']:.4f}, "
          f"mean |T/T_d - 1| = {s['mean_abs_dev']:.4f} (paper's test: below 0.01)")
    print(f"Production: energy drift = {s['drift']:.1e}, Gamma_eff = {s['gamma_eff']:.3f}")

    te, eq = load_energy(p, "Equilibration")
    tp, pr = load_energy(p, "Production")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.8), gridspec_kw={"width_ratios": [1, 2]})
    ax1.plot(te, eq["Temperature"] / p["T"], lw=1.5)
    ax1.axhline(1.0, color="k", lw=0.8, ls="--")
    ax1.set(xlabel=r"$t\,\omega_p$", ylabel=r"$T/T_d$", title="Equilibration (thermostat from step 50)")
    ax2.plot(tp, pr["Temperature"] / p["T"], lw=0.6)
    ax2.axhline(1.0, color="k", lw=0.8, ls="--")
    ax2.axhspan(0.99, 1.01, color="0.85", zorder=0, label="target ± 1%")
    ax2.set(xlabel=r"$t\,\omega_p$", ylabel=r"$T/T_d$", title="Production (no thermostat)")
    ax2.legend(loc="upper right", frameon=False)
    fig.tight_layout()
    fig.savefig(results_path(f"temperature_{p['job']}.png"), dpi=150)
    print(f"Saved results/temperature_{p['job']}.png")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else DEFAULT_INPUT)