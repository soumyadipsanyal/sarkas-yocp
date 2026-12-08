# sarkas-yocp

This is my analysis of the output of the Molecular dynamics of the Yukawa one-component plasma (YOCP) with [Sarkas](https://github.com/murillo-group/sarkas). The goal for the work, as of now, is to calculate the self-diffusion coefficient from the Green–Kubo relation, and then check it against the fit of Ohta and Hamaguchi (2000).

## System

The screened Coulomb (Yukawa) potential φ(r) ∝ e^(−κr/a)/r is through where the ions interact. In this equation, a is the Wigner–Seitz radius. The coupling Γ = (Ze)²/(a k_B T) and the screening κ = a/λ are setting the state. All times are in units of 1/ω_p. The reduced diffusion coefficient is D* = D/(a²ω_p).

| Setting | Value |
|---|---|
| Particles | 1,000 carbon ions (Z = 6), n = 1.137 × 10²³ cm⁻³ |
| State | κ = 2, Γ = 20 (T = 2.349 × 10⁵ K) |
| Forces | Yukawa pair sums, cut-off 5a |
| Integrator | velocity Verlet, Δt = 0.05/ω_p |
| Equilibration | 100/ω_p with a Berendsen thermostat, from uniform random positions |
| Production | 1,000/ω_p without a thermostat, velocities saved every 0.2/ω_p |

## Layout

- `inputs/` Sarkas input files
- `scripts/run_sim.py` runs Sarkas on one of the input files
- `analysis/` analysis code
- `results/` figures and result files

## Setup (Windows, Anaconda Prompt)

```
conda create -n sarkas -c conda-forge --override-channels python=3.9 pip -y
conda activate sarkas
pip install -r requirements.txt
pip install --no-deps https://github.com/murillo-group/sarkas/archive/02dd14b5e7bc066a677a7e81543781b7f0b031d3.zip
```

## Running

```
python scripts/run_sim.py inputs/yocp_k2_g20.yaml
```

A run's duration depends on the specs of the computer. It took around four minutes on my Razer Blade 16 (Intel Core I9 Ultra, 32 GB RAM, RTX 5080 GPU). For the analysis:

```
python analysis/check_temperature.py
python analysis/vacf.py
python analysis/green_kubo.py
python analysis/ohta_hamaguchi.py
python analysis/windowing.py
```

Each analysis script reads `inputs/yocp_k2_g20.yaml` as the simulaton was only run on it. After running simulations on any additional input files, the analysis run lines need to mention the exact input file, as shown below for the second seed:

```
python scripts/run_sim.py inputs/yocp_k2_g20_s2.yaml
python analysis/check_temperature.py inputs/yocp_k2_g20_s2.yaml
python analysis/vacf.py inputs/yocp_k2_g20_s2.yaml
python analysis/green_kubo.py inputs/yocp_k2_g20_s2.yaml
python analysis/ohta_hamaguchi.py inputs/yocp_k2_g20_s2.yaml
python analysis/windowing.py inputs/yocp_k2_g20_s2.yaml
python analysis/compare_seeds.py
```

## Results

These are all from my first run, `inputs/yocp_k2_g20.yaml`. The last two rows uses `inputs/yocp_k2_g20_s2.yaml` as well.

| Quantity | Value |
|---|---|
| Peak temperature after the random start (check_temperature) | 3.68 T_d at t = 2.50/ω_p |
| Production: mean of T/T_d (check_temperature) | 0.9978 |
| Production: mean of abs(T/T_d − 1), the 1% test of Silvestri, Johnson and Murillo (check_temperature) | 0.0102 |
| Effective coupling Γ_eff = Γ / mean(T/T_d) (check_temperature) | 20.045 |
| Z(0), which should equal 1/Γ_eff (vacf) | 0.04989 |
| D* with the integral cut at t = 20/ω_p and 40/ω_p (green_kubo) | 0.08920 and 0.09542 |
| D* plateau: mean over cut-offs from 100/ω_p to 200/ω_p (green_kubo) | 0.09875 |
| Ohta–Hamaguchi fit at Γ_eff (ohta_hamaguchi) | 0.09632, 2.5% below the plateau |
| D* at the Madras–Sokal window, c = 6 and c = 10 (windowing) | 0.09452 and 0.09660 |
| Second seed, `inputs/yocp_k2_g20_s2.yaml`: plateau D* (compare_seeds) | 0.09762 |
| Both seeds: plateau D*, mean ± half the difference (compare_seeds) | 0.09819 ± 0.00057 |

![D* against the cut-off of the Green–Kubo integral, with the Ohta–Hamaguchi fit](results/d_vs_fit_yocp_k2_g20.png)

## Notes

The input file is adapted from the YOCP example in the Sarkas repository (`docs/examples/YOCP/input_files/yocp_transport.yaml`). The analysis code is based on my understanding of the references.

## References

- L. G. Silvestri, L. J. Stanek, G. Dharuman, Y. Choi and M. S. Murillo, Sarkas: A fast pure-python molecular dynamics suite for plasma physics, Comput. Phys. Commun. 272, 108245 (2022).
- H. Ohta and S. Hamaguchi, Phys. Plasmas 7, 4506 (2000).
- Silvestri, Johnson and Murillo, Adaptive Equilibration of Molecular Dynamics Simulations, arXiv:2505.04362 (2025).
- N. Madras and A. D. Sokal, J. Stat. Phys. 50, 109 (1988), Appendix C (automatic windowing).
- A. D. Sokal, Monte Carlo Methods in Statistical Mechanics: Foundations and New Algorithms, lecture notes (1996).
