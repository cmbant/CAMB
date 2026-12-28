"""
Time the calculations in the CHANGELOG speed table with two installed CAMB versions, using 1 and 2 threads.

Usage: python mac_timing.py OLD_PYTHON NEW_PYTHON
"""

import json
import os
import subprocess
import sys
import time

THREADS = (1, 2)
ROUNDS = 2  # separate processes per version and thread count, interleaved to average over changes in machine speed
CASES = {
    "Default lensed CMB, lmax=4000": {"lmax": 4000},
    "with matter power at 25 redshifts, kmax=10": {"lmax": 4000, "matter_power": True},
    "omk=-0.05, lmax=2500": {"lmax": 2500, "omk": -0.05},
    "Three source windows, lmax=2000": {"lmax": 2000, "windows": True},
}
# 2.0.5 / 2.1.0 ratios for one thread given in CHANGELOG.md
CHANGELOG_RATIOS = (2.7 / 0.13, 3.5 / 0.16, 11.7 / 0.77, 5.3 / 0.45)


def make_params(lmax, omk=0.0, matter_power=False, windows=False):
    import numpy as np

    import camb
    from camb.sources import GaussianSourceWindow

    extra = {"redshifts": np.linspace(0, 3, 25), "kmax": 10} if matter_power else {}
    pars = camb.set_params(
        H0=67.4, ombh2=0.0224, omch2=0.12, mnu=0.06, omk=omk, tau=0.055, As=2.1e-9, ns=0.965, lmax=lmax, **extra
    )
    if windows:
        pars.SourceWindows = [
            GaussianSourceWindow(redshift=0.5, source_type="counts", sigma=0.1),
            GaussianSourceWindow(redshift=1.0, source_type="counts", sigma=0.2),
            GaussianSourceWindow(redshift=1.0, source_type="lensing", sigma=0.3),
        ]
    return pars


def run_cases():
    """Child process: print the best time of each case, excluding the first call"""
    import camb

    times = {}
    for name, settings in CASES.items():
        pars = make_params(**settings)
        camb.get_results(pars)
        best, total, count = float("inf"), 0.0, 0
        while not count or (total < 3 and count < 10):
            start = time.perf_counter()
            camb.get_results(pars)
            elapsed = time.perf_counter() - start
            best, total, count = min(best, elapsed), total + elapsed, count + 1
        times[name] = best
    print(json.dumps({"version": camb.__version__, "times": times}))


def main(pythons):
    best = {}
    versions = {}
    for _ in range(ROUNDS):
        for threads in THREADS:
            for label, python in zip(("old", "new"), pythons):
                env = dict(os.environ, OMP_NUM_THREADS=str(threads))
                output = subprocess.run(
                    [python, __file__, "--child"], env=env, check=True, stdout=subprocess.PIPE, text=True
                ).stdout
                result = json.loads(output.strip().splitlines()[-1])
                versions[label] = result["version"]
                for name, seconds in result["times"].items():
                    key = label, threads, name
                    best[key] = min(seconds, best.get(key, seconds))
                print(label, result["version"], f"threads={threads}", result["times"], flush=True)

    old, new = versions["old"], versions["new"]
    lines = [
        f"Best time in seconds after the first call, {os.cpu_count()} CPUs",
        "",
        (
            f"| Calculation | {old} 1T | {new} 1T | ratio 1T | CHANGELOG ratio | {old} 2T | {new} 2T | ratio 2T "
            f"| {old} 1T/2T | {new} 1T/2T |"
        ),
        "|---" * 10 + "|",
    ]
    for name, expected in zip(CASES, CHANGELOG_RATIOS):
        o1, o2 = best["old", 1, name], best["old", 2, name]
        n1, n2 = best["new", 1, name], best["new", 2, name]
        lines.append(
            f"| {name} | {o1:.2f} | {n1:.3f} | {o1 / n1:.1f} | {expected:.0f} | {o2:.2f} | {n2:.3f} | {o2 / n2:.1f} "
            f"| {o1 / o2:.2f} | {n1 / n2:.2f} |"
        )
    table = "\n".join(lines)
    print(table)
    if summary := os.getenv("GITHUB_STEP_SUMMARY"):
        with open(summary, "a", encoding="utf-8") as f:
            f.write(table + "\n")


if __name__ == "__main__":
    if sys.argv[1:] == ["--child"]:
        run_cases()
    else:
        main(sys.argv[1:3])
