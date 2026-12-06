"""Shared helpers: run parameters from the Sarkas input file, paths, and loaders.

Units. Sarkas runs in cgs here. Everything is converted to plasma units: lengths in a (the
Wigner-Seitz radius), times in 1/omega_p and velocities in a*omega_p. In these units
Z(0) = <v^2> = 1/Gamma_eff, and the Green-Kubo integral gives D* = D/(a^2 omega_p) directly.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import yaml

REPO = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = REPO / "inputs" / "yocp_k2_g20.yaml"
RESULTS_DIR = REPO / "results"

E_CGS = 4.80320471e-10   # elementary charge in esu; Sarkas's header shows 6e = 2.881923e-09
KB_CGS = 1.380649e-16    # Boltzmann constant in erg/K
EV_IN_K = 11604.518      # 1 eV / k_B in kelvin


def load_params(input_file=DEFAULT_INPUT):
    """Run parameters from a Sarkas input file, with a, omega_p, Gamma and the output folder.

    Reading the numbers from the input file, instead of typing them in, means the same code
    works for the second seed or another Gamma without edits.
    """
    with open(input_file) as f:
        cfg = yaml.safe_load(f)
    sp = cfg["Particles"][0]["Species"]
    n, m, Z = sp["number_density"], sp["mass"], sp["Z"]
    T = sp["temperature"] if "temperature" in sp else sp["temperature_eV"] * EV_IN_K
    q2 = (Z * E_CGS) ** 2                          # (Ze)^2 in erg cm
    a = (3.0 / (4.0 * np.pi * n)) ** (1.0 / 3.0)   # Wigner-Seitz radius: (4/3) pi a^3 n = 1
    wp = np.sqrt(4.0 * np.pi * n * q2 / m)         # ion plasma frequency
    job = cfg["IO"]["job_dir"]
    sim_dir = REPO / cfg["IO"].get("simulations_dir", "SarkasSimulations") / job / "Simulation"
    return {"n": n, "m": m, "Z": Z, "T": T, "a": a, "wp": wp, "gamma": q2 / (a * KB_CGS * T),
            "kappa": cfg["Potential"]["kappa"], "job": job, "sim_dir": sim_dir}


def load_energy(p, phase):
    """Time in 1/omega_p and the energy table of one phase, "Equilibration" or "Production".

    Columns: Time (s), Total Energy, Total Kinetic Energy, Total Potential Energy, Temperature (K).
    """
    df = pd.read_csv(p["sim_dir"] / phase / f"{phase}Energy_{p['job']}.csv", index_col=False)
    df = df.sort_values("Time")
    return df["Time"].to_numpy() * p["wp"], df


def results_path(name):
    """Path of an output file in results/, creating the folder if needed."""
    RESULTS_DIR.mkdir(exist_ok=True)
    return RESULTS_DIR / name