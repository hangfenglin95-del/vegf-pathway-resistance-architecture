#!/usr/bin/env python3
"""Run the CBC revision analyses using the frozen inputs in this archive."""

import argparse
import os
from pathlib import Path
from shutil import which
from subprocess import run
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1 or (os.name == "nt" and args.workers != 1):
        parser.error("Use at least one worker, and use one worker on Windows.")
    for executable in ("Rscript", "soffice"):
        if which(executable) is None:
            parser.error(f"{executable} must be on PATH. See README.md.")

    root = Path(__file__).resolve().parent
    scripts = root / "scripts"
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    env = {**os.environ, "CBC_WORKERS": str(args.workers)}

    def rscript(name, *arguments):
        run(["Rscript", str(scripts / name), *(str(arg) for arg in arguments)],
            env=env, check=True)

    rscript("cbc_full_reanalysis.R", root, output)
    rscript("cbc_reanalysis.R", "gbm", root, output / "gbm")
    leading_edge = output / "leading_edge"
    rscript("cbc_full_reanalysis.R", root, leading_edge, "leading-edge-universe")

    experimental = output / "正式实验情境" / "六条通路结果对照.tsv"
    run([sys.executable, str(scripts / "cbc_leading_edge.py"),
         str(experimental),
         str(leading_edge / "可测通路基因.tsv"), str(leading_edge)], check=True)

    rscript("cbc_gbm_composition.R", root, root / "inputs" / "cell_markers.tsv",
            output / "cell_markers", experimental)


if __name__ == "__main__":
    main()
