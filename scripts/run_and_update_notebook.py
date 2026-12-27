"""
Run a notebook in the docs folder, saving the updated outputs and an .html version. The notebook is not changed if there are errors.

Usage: python scripts/run_and_update_notebook.py [CAMBdemo|CMBlensing|ScalEqs|...] [--timeout 600] [--no-html]

Needs jupyter (pip install jupyter). Uses the version of camb that is imported from the docs folder, as printed at the start
of the main notebooks. Figures use the local matplotlib settings.
"""

import argparse
import subprocess
import sys
from pathlib import Path


def nbconvert(notebook, *args):
    subprocess.run([sys.executable, "-m", "nbconvert", *args, str(notebook)], check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("notebook", nargs="?", default="CAMBdemo", help="name in docs, or path (default: CAMBdemo)")
    parser.add_argument("--timeout", type=int, default=600, help="maximum time for each cell in seconds (default: 600)")
    parser.add_argument("--no-html", action="store_true", help="do not make the .html version")
    args = parser.parse_args()

    path = Path(args.notebook)
    if not path.is_file():
        path = (Path(__file__).resolve().parents[1] / "docs" / args.notebook).with_suffix(".ipynb")
    options = [f"--ExecutePreprocessor.timeout={args.timeout}", "--ExecutePreprocessor.record_timing=False"]
    nbconvert(path, "--to", "notebook", "--execute", "--inplace", *options)
    if not args.no_html:
        nbconvert(path, "--to", "html")
