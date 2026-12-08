# sarkas-yocp

Molecular dynamics of the Yukawa one-component plasma (YOCP) with [Sarkas](https://github.com/murillo-group/sarkas), and my own analysis of the output. The first goal is the self-diffusion coefficient from the Green–Kubo relation, checked against the fit of Ohta and Hamaguchi (2000).

## System

Ions interact through the screened Coulomb (Yukawa) potential φ(r) ∝ e^(−κr/a)/r, where a is the Wigner–Seitz radius. The state is set by the coupling Γ = (Ze)²/(a k_B T) and the screening κ = a/λ. Times are in units of 1/ω_p, and the reduced diffusion coefficient is D* = D/(a²ω_p).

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
- `scripts/run_sim.py` runs Sarkas on an input file
- `analysis/` my analysis code
- `results/` figures and small result files

## Setup (Windows, Anaconda Prompt)

```
conda create -n sarkas -c conda-forge --override-channels python=3.9 pip -y
conda activate sarkas
pip install -r requirements.txt
pip install --no-deps https://github.com/murillo-group/sarkas/archive/02dd14b5e7bc066a677a7e81543781b7f0b031d3.zip
```

## Running

From this folder:

```
python scripts/run_sim.py inputs/yocp_k2_g20.yaml
```

A run takes about four minutes on a laptop. Then the analysis, from the same folder:

```
python analysis/check_temperature.py
python analysis/vacf.py
python analysis/green_kubo.py
python analysis/ohta_hamaguchi.py
python analysis/windowing.py
```

Each analysis script reads `inputs/yocp_k2_g20.yaml` unless you give it another input file.

For the second seed:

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

None yet.

## Notes

The input file is adapted from the YOCP example in the Sarkas repository (`docs/examples/YOCP/input_files/yocp_transport.yaml`). The analysis code is based on my understanding of the references.

## References

- L. G. Silvestri, L. J. Stanek, G. Dharuman, Y. Choi and M. S. Murillo, Sarkas: A fast pure-python molecular dynamics suite for plasma physics, Comput. Phys. Commun. 272, 108245 (2022).
- H. Ohta and S. Hamaguchi, Phys. Plasmas 7, 4506 (2000).
- Silvestri, Johnson and Murillo, Adaptive Equilibration of Molecular Dynamics Simulations, arXiv:2505.04362 (2025).
- N. Madras and A. D. Sokal, J. Stat. Phys. 50, 109 (1988), Appendix C (automatic windowing).
- A. D. Sokal, Monte Carlo Methods in Statistical Mechanics: Foundations and New Algorithms, lecture notes (1996).
