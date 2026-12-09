import argparse
import json
import os
import subprocess
import time
from pathlib import Path

import psutil


BALTAMATICA_HOME = os.environ.get("BALTAMATICA_HOME")
if not BALTAMATICA_HOME:
    raise RuntimeError("Set BALTAMATICA_HOME before running this script")
CLI = Path(BALTAMATICA_HOME) / "lib" / "baltamaticaCLI.exe"


def process_tree_rss(process):
    processes = [process]
    try:
        processes.extend(process.children(recursive=True))
    except psutil.Error:
        pass

    total = 0
    for item in processes:
        try:
            total += item.memory_info().rss
        except psutil.Error:
            pass
    return total


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("script")
    parser.add_argument("marker")
    parser.add_argument("memory_output")
    args = parser.parse_args()

    root = Path(__file__).resolve().parent
    marker = root / args.marker
    memory_output = root / args.memory_output
    marker.unlink(missing_ok=True)

    process = subprocess.Popen(
        [str(CLI), "-nodesktop", "-m", args.script],
        cwd=root,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    ps_process = psutil.Process(process.pid)
    baseline = None
    peak = 0

    while process.poll() is None:
        if marker.exists() and baseline is None:
            baseline = process_tree_rss(ps_process)
            peak = baseline
        if baseline is not None:
            peak = max(peak, process_tree_rss(ps_process))
        time.sleep(0.002)

    output, _ = process.communicate()
    print(output, end="")
    marker.unlink(missing_ok=True)
    if process.returncode != 0:
        raise SystemExit(process.returncode)
    if baseline is None:
        raise RuntimeError("The benchmark marker was not observed.")

    result = {
        "baseline_rss_mb": baseline / (1024**2),
        "peak_rss_mb": peak / (1024**2),
        "incremental_peak_mb": (peak - baseline) / (1024**2),
        "sampling_interval_ms": 2,
        "scope": "launcher plus recursive child processes",
    }
    memory_output.write_text(
        json.dumps(result, indent=2),
        encoding="utf-8",
    )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
