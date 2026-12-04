"""scVarSim: simulate 10x scRNA-seq reads that carry germline SNPs/indels, RNA editing and
clonal somatic mutations, together with their ground truth.

Command line: `scvarsim prepare`, `scvarsim simulate`, `scvarsim check` (see README.md and tutorials/).
The simulation model is the one that generated the scVarSim 20261110 data
(scvarsim/simulator.py, around the frozen engine scvarsim/engine.py).
"""
import warnings

__version__ = "2.0.0"

# The engine logs one pandas FutureWarning per read; it does not affect results.
warnings.filterwarnings("ignore", category=FutureWarning)
