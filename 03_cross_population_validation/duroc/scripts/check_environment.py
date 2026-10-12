#!/usr/bin/env python3
import importlib
import shutil
import subprocess
import sys


def main():
    required = ["numpy", "pandas", "scipy", "h5py", "openpyxl"]
    missing = []
    versions = []
    for name in required:
        try:
            mod = importlib.import_module(name)
            versions.append((name, getattr(mod, "__version__", "unknown")))
        except Exception as exc:
            missing.append(f"{name}: {exc}")
    if not shutil.which("Rscript"):
        missing.append("Rscript: executable not found")
    else:
        rcheck = subprocess.run(
            ["Rscript", "-e",
             "p<-c('data.table','ggplot2','scales'); "
             "m<-p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)]; "
             "if(length(m)) stop(paste('missing R packages:',paste(m,collapse=',')))"],
            text=True, capture_output=True)
        if rcheck.returncode:
            missing.append("R packages: " + (rcheck.stderr.strip() or rcheck.stdout.strip()))
    for name, version in versions:
        print(f"{name}\t{version}")
    print(f"python\t{sys.version.split()[0]}")
    if missing:
        raise SystemExit("Missing runtime requirements:\n" + "\n".join(missing))
    print("ENVIRONMENT_CHECK=PASS")


if __name__ == "__main__":
    main()
