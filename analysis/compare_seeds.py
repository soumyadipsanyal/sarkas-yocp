"""Run-to-run spread from runs with different seeds.

One run gives one number. A run with another seed starts from different random positions and
velocities, so its trajectory is independent of the first; the spread between runs estimates the
statistical error of a single run. With only two runs, quote the mean and half the difference.

Run the second simulation and vacf.py on it first:
    python scripts/run_sim.py inputs/yocp_k2_g20_s2.yaml
    python analysis/vacf.py inputs/yocp_k2_g20_s2.yaml
Usage, from the repository folder:
    python analysis/compare_seeds.py [input file] [input file] ...
With no arguments it compares inputs/yocp_k2_g20.yaml and inputs/yocp_k2_g20_s2.yaml.
"""

import sys

import numpy as np

from check_temperature import temperature_summary
from common import REPO, load_params
from green_kubo import load_vacf, plateau, running_integral
from ohta_hamaguchi import d_fit
from windowing import window_index

DEFAULT_INPUTS = [REPO / "inputs" / "yocp_k2_g20.yaml", REPO / "inputs" / "yocp_k2_g20_s2.yaml"]


def summary(input_file):
    """Gamma_eff, plateau D*, windowed D* (c = 10) and the fit value for one run."""
    p = load_params(input_file)
    gamma_eff = temperature_summary(p)["gamma_eff"]
    t, z = load_vacf(p["job"])
    d = running_integral(t, z)
    return {"job": p["job"], "gamma_eff": gamma_eff, "plateau": plateau(t, d)[0],
            "window_c10": d[window_index(t, z, 10)], "fit": d_fit(gamma_eff, p["kappa"])}


def main(files):
    rows = [summary(f) for f in files]
    for r in rows:
        print(f"{r['job']}: Gamma_eff = {r['gamma_eff']:.3f}, plateau D* = {r['plateau']:.5f}, "
              f"window (c = 10) D* = {r['window_c10']:.5f}, fit = {r['fit']:.5f}")
    for key in ["plateau", "window_c10"]:
        vals = np.array([r[key] for r in rows])
        half = np.ptp(vals) / 2
        print(f"{key}: mean {vals.mean():.5f}, half-difference {half:.5f} ({100 * half / vals.mean():.1f}%)")


if __name__ == "__main__":
    main(sys.argv[1:] if len(sys.argv) > 2 else DEFAULT_INPUTS)