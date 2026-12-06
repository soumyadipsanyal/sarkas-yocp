"""Velocity autocorrelation function Z(t) = < v_i(t0) . v_i(t0 + t) >, averaged over particles i
and over every time origin t0.

Method. The direct double loop over origins and lags costs O(n^2) per particle and component;
the FFT gives the same sums in O(n log n) (Wiener-Khinchin theorem). Two details make it exact:
zero-pad each series to twice its length, so the FFT's circular correlation (which wraps the
end of the series round to the start) becomes the ordinary one; and divide lag k by n - k, the
number of origins that contribute to it, so every lag is an average. See Numerical Recipes,
section 13.2. Particles are processed 100 at a time to keep the FFT arrays small.

Checks: Z(0) = <v^2> = 1/Gamma_eff (equipartition), and the FFT agrees with a brute-force loop.

Usage, from the repository folder: python analysis/vacf.py [input file]
Writes results/vacf_<job>.csv (t and Z up to t = 200) and results/vacf_<job>.png.
"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common import DEFAULT_INPUT, load_energy, load_params, load_velocities, results_path

T_MAX = 200.0   # keep Z up to t = 200/omega_p: longer lags have few origins and are mostly noise


def autocorr(x):
    """Autocorrelation along axis 0 of every column of x, averaged over time origins."""
    n = x.shape[0]
    f = np.fft.rfft(x, n=2 * n, axis=0)
    acf = np.fft.irfft(f * np.conj(f), n=2 * n, axis=0)[:n]
    return acf / (n - np.arange(n)).reshape((n,) + (1,) * (x.ndim - 1))


def vacf(v, chunk=100):
    """Z(t) for v of shape (n_times, n_particles, 3): summed over x, y, z, averaged over particles."""
    n_t, n_p, _ = v.shape
    z = np.zeros(n_t)
    for i in range(0, n_p, chunk):
        z += autocorr(v[:, i:i + chunk, :]).sum(axis=(1, 2))
    return z / n_p


def direct(v, lags):
    """Brute force for the given lags: mean of v(t0) . v(t0 + k) over origins and particles."""
    return np.array([np.mean(np.sum(v[:v.shape[0] - k] * v[k:], axis=2)) for k in lags])


def main(input_file):
    p = load_params(input_file)
    t, v = load_velocities(p)
    dt = t[1] - t[0]
    print(f"Velocities: {v.shape} (times, particles, components), spacing {dt:.3f}/omega_p")
    z = vacf(v)
    _, pr = load_energy(p, "Production")
    gamma_eff = p["gamma"] / (pr["Temperature"].to_numpy() / p["T"]).mean()
    print(f"Z(0) = {z[0]:.5f}, <v^2> = {np.mean(np.sum(v**2, axis=2)):.5f}, 1/Gamma_eff = {1 / gamma_eff:.5f}")
    lags = [0, 5, 25, 100]
    sub = v[:, :20, :]
    print("FFT agrees with brute force on 20 particles:",
          np.allclose(vacf(sub)[lags], direct(sub, lags), rtol=1e-9, atol=1e-12))
    for tt in [1, 2, 5, 10, 20, 50]:
        print(f"Z({tt})/Z(0) = {z[int(round(tt / dt))] / z[0]:.4f}")

    keep = t - t[0] <= T_MAX + 1e-9
    lag = t[keep] - t[0]
    out = results_path(f"vacf_{p['job']}.csv")
    np.savetxt(out, np.column_stack([lag, z[keep]]), delimiter=",", header="t_omega_p,Z", comments="")
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    ax.plot(lag, z[keep] / z[0], lw=1.5)
    ax.axhline(0.0, color="k", lw=0.8)
    ax.set(xlim=(0, 60), xlabel=r"$t\,\omega_p$", ylabel=r"$Z(t)/Z(0)$",
           title=rf"Velocity autocorrelation, $\kappa$ = {p['kappa']:g}, $\Gamma$ = {p['gamma']:.0f}")
    fig.tight_layout()
    fig.savefig(results_path(f"vacf_{p['job']}.png"), dpi=150)
    print(f"Saved results/vacf_{p['job']}.csv and results/vacf_{p['job']}.png")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else DEFAULT_INPUT)