"""Locate the external programs scVarSim calls, and `scvarsim check`."""
import glob
import os
import shutil
import subprocess
import sys

PROGRAMS = ["samtools", "bcftools", "bedtools", "seqtk", "umi_tools", "bgzip", "tabix",
            "java", "Rscript"]
R_PACKAGES = ["scDesign2", "Seurat", "Rsubread", "pscl", "MASS", "Matrix", "tidyverse",
              "devtools", "BiocManager"]
PY_MODULES = ["pysam", "vcfpy", "gffpandas", "rpy2", "scReadSim", "Bio", "joblib", "tqdm"]


def find_jar(name, env_var):
    if os.environ.get(env_var):
        return os.environ[env_var]
    roots = [sys.prefix]
    exe = shutil.which(name)
    if exe:
        roots.append(os.path.dirname(os.path.dirname(os.path.realpath(exe))))
        roots.append(os.path.dirname(os.path.dirname(exe)))
    for root in roots:
        for jar in sorted(glob.glob(os.path.join(root, "share", name + "*", name + ".jar"))):
            return jar
    return None


def find_tools():
    missing = [p for p in PROGRAMS if shutil.which(p) is None]
    fgbio, picard = find_jar("fgbio", "FGBIO_JAR"), find_jar("picard", "PICARD_JAR")
    if fgbio is None:
        missing.append("fgbio.jar (or set FGBIO_JAR)")
    if picard is None:
        missing.append("picard.jar (or set PICARD_JAR)")
    if missing:
        raise SystemExit("scVarSim cannot find: %s\nActivate the environment first: "
                         "conda activate scvarsim" % ", ".join(missing))
    where = lambda p: os.path.dirname(shutil.which(p))
    return {"samtools_dir": where("samtools"), "bedtools_dir": where("bedtools"),
            "seqtk_dir": where("seqtk"), "fgbio_jar": fgbio, "picard_jar": picard}


def check():
    ok = True
    print("programs")
    for p in PROGRAMS:
        path = shutil.which(p)
        ok &= path is not None
        print("  %-10s %s" % (p, path or "MISSING"))
    for name, var in (("fgbio", "FGBIO_JAR"), ("picard", "PICARD_JAR")):
        jar = find_jar(name, var)
        ok &= jar is not None
        print("  %-10s %s" % (name + ".jar", jar or "MISSING"))
    print("python modules")
    for m in PY_MODULES:
        try:
            __import__(m)
            print("  %-10s ok" % m)
        except Exception as err:                       # noqa: BLE001
            ok = False
            print("  %-10s MISSING (%s)" % (m, err))
    print("R packages")
    if shutil.which("Rscript"):
        code = ("for (p in c(%s)) cat(p, if (requireNamespace(p, quietly=TRUE)) "
                "as.character(packageVersion(p)) else 'MISSING', '\\n')"
                % ",".join('"%s"' % p for p in R_PACKAGES))
        res = subprocess.run(["Rscript", "-e", code], stdout=subprocess.PIPE,
                             stderr=subprocess.DEVNULL, universal_newlines=True)
        for line in res.stdout.splitlines():
            name, ver = line.split()[:2]
            bad = ver == "MISSING" or (name == "Seurat" and ver != "4.4.0")
            ok &= not bad
            note = "  (scReadSim needs Seurat 4.4.0)" if name == "Seurat" and bad else ""
            print("  %-10s %s%s" % (name, ver, note))
    if not ok:
        print("\nSomething is missing. See the Installation section of README.md.")
    else:
        print("\nAll good.")
    return ok
