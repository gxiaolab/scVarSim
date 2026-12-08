"""scVarSim: simulate 10x scRNA-seq reads that carry germline SNPs/indels, RNA editing and
clonal somatic mutations, together with their ground truth.

Command line: `scvarsim prepare`, `scvarsim simulate`, `scvarsim check` (see README.md and tutorials/).
The simulation model is the one that generated the scVarSim 20261110 data
(scvarsim/simulator.py, around the frozen engine scvarsim/engine.py).
"""
import warnings

__version__ = "2.0.1"

# The engine logs one pandas FutureWarning per read; it does not affect results.
warnings.filterwarnings("ignore", category=FutureWarning)


def _read_variant_lists_as_text():
    """Make the engine read the haplotype column of its variant lists as text.

    The engine (frozen, see engine.py) writes SNPs.txt and indels.txt with an `allelic` column
    ("0", "1" or "homo") and reads them back with pandas.read_csv, then compares the column
    with the strings "0", "1" and "homo". When a list holds no homozygous variant, pandas
    reads the column as integers and those comparisons never match: a phased SNP is then
    placed on both haplotypes and a phased indel on neither. Reading the column as text gives
    the behavior of a list that contains a homozygous variant, for every list. The engine also
    runs in worker processes, which import this package first, so the fix is installed here.
    """
    import os
    import pandas as pd
    if getattr(pd.read_csv, "_scvarsim_variant_lists", False):
        return
    original = pd.read_csv

    def read_csv(filepath_or_buffer, *args, **kwargs):
        if (isinstance(filepath_or_buffer, (str, os.PathLike)) and "dtype" not in kwargs
                and os.path.basename(str(filepath_or_buffer)) in ("SNPs.txt", "indels.txt")):
            kwargs["dtype"] = {"allelic": str}
        return original(filepath_or_buffer, *args, **kwargs)

    read_csv.__doc__ = original.__doc__
    read_csv._scvarsim_variant_lists = True
    pd.read_csv = read_csv


_read_variant_lists_as_text()
