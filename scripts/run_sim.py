"""Run a Sarkas simulation from a YAML input file.

Usage, from the repository folder:
    python scripts/run_sim.py inputs/yocp_k2_g20.yaml
With no argument it runs inputs/yocp_k2_g20.yaml.
Sarkas writes its output to SarkasSimulations/ in the folder you run it from.
"""
import sys
import warnings

warnings.filterwarnings("ignore")      # hides a harmless pkg_resources deprecation warning

import matplotlib

matplotlib.use("Agg")                  # no plot windows pop up during the run

from sarkas.processes import Simulation

if __name__ == "__main__":
    input_file = sys.argv[1] if len(sys.argv) > 1 else "inputs/yocp_k2_g20.yaml"
    sim = Simulation(input_file)
    sim.setup(read_yaml=True)
    sim.run()
