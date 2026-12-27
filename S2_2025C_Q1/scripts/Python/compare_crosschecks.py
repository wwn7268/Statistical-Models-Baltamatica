"""Compatibility entry point. See S2_2025C_Q1/README.md for the V5 workflow."""
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent

if __name__ == "__main__":
    print("Using the current V5 workflow. See S2_2025C_Q1/README.md.", flush=True)
    subprocess.run(["Rscript", "--vanilla", HERE.parent / "R/crosscheck_wb_lme.R"], check=True)
    subprocess.run([sys.executable, HERE / "crosscheck_wb_mixedlm.py", *sys.argv[1:]], check=True)
