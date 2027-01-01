"""
Time standard models for different numbers of threads, showing where the time is spent, optionally comparing with other
CAMB versions. Also times calculating only the background and thermal history, and finding H0 from thetastar. Each is the
fastest of a number of runs (after one that is not timed, as it precomputes Bessel functions etc.), and the versions are
run in turn so that changes in the load of the computer affect all of them.

Usage: python scripts/benchmark.py [--lmax 4500] [--boost 2] [--threads 1 4 8] [--models flat closed] [--compare DIR ...]
where each DIR is another CAMB source directory in which it has been built (python setup.py make).
"""

import argparse
import os
import re
import subprocess
import sys
import time
from pathlib import Path

EDE = {"dark_energy_model": "EarlyQuintessence", "zc": 3500, "fde_zc": 0.05, "theta_i": 2.8, "n": 3}
MODELS = {
    "flat": {},
    "flat_mpk": {"redshifts": [0, 0.5, 1, 2], "kmax": 5, "NonLinear": "NonLinear_both"},
    "open": {"omk": 0.03},
    "closed": {"omk": -0.03},
    "very_closed": {"omk": -0.1},
    "tensors": {"r": 0.1, "WantTensors": True},
    "w0wa": {"dark_energy_model": "ppf", "w": -0.8, "wa": -0.7},
    "ede": EDE,
}
# Calculations without perturbations
BACKGROUND_MODELS = {"background": {}, "background_ede": EDE, "thetastar": {"H0": None, "thetastar": 0.0104}}
# Names of the times given by CAMB with DebugMsgs
STAGES = {
    "InitVars": "background",
    "source calculation": "evolution",
    "NonLinear sources": "non-linear",
    "Integration": "line of sight",
    "final CL output": "C_l",
    "lensed correlation transforms": "lensing",
}


def run_model(name, lmax, repeats, boost):
    """Run in a process that imports the CAMB version to use, printing the time of each run after its DebugMsgs times"""
    import camb

    background = name in BACKGROUND_MODELS
    if background:
        repeats *= 10  # as these are fast
    else:
        camb.config.DebugMsgs = True
        camb.config.FeedbackLevel = 1
    params = {"H0": 67.5, "omch2": 0.12, "tau": 0.054, "lmax": lmax} | (MODELS | BACKGROUND_MODELS)[name]
    for i in range(repeats + 1):
        start = time.perf_counter()
        # change parameters slightly, so that nothing can be reused
        pars = camb.set_params(ombh2=0.0224 + 1e-7 * i, **params)
        pars.set_accuracy(AccuracyBoost=boost, lSampleBoost=boost, lAccuracyBoost=boost)
        if name != "thetastar":  # (otherwise time setting the parameters, which finds H0)
            start = time.perf_counter()
            (camb.get_background if background else camb.get_results)(pars)
        print(f"Time for total: {time.perf_counter() - start}", flush=True)


def fastest_run(tree, name, threads, args):
    """Times in ms of each stage for the fastest run"""
    command = [sys.executable, __file__, "--run", name, "--lmax", str(args.lmax), "--repeats", str(args.repeats)]
    command += ["--boost", str(args.boost)]
    env = os.environ | {"PYTHONPATH": str(tree), "OMP_NUM_THREADS": str(threads)}
    output = subprocess.run(command, env=env, check=True, stdout=subprocess.PIPE, text=True).stdout
    runs = [{}]
    for stage, seconds in re.findall(r"Tim(?:e|ing) for (.+?): +(\S+)", output):
        stage = STAGES.get(stage, stage)
        runs[-1][stage] = runs[-1].get(stage, 0) + float(seconds) * 1000
        if stage == "total":
            runs.append({})
    return min(runs[1:-1], key=lambda run: run["total"])


def main():
    cores = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count()
    all_models = [*MODELS, *BACKGROUND_MODELS]
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--lmax", type=int, default=4500)
    parser.add_argument("--threads", type=int, nargs="+", default=[1, *range(2, cores + 1, 2)])
    parser.add_argument("--boost", type=float, default=1, help="AccuracyBoost, lSampleBoost and lAccuracyBoost")
    parser.add_argument("--models", nargs="+", choices=all_models, default=all_models)
    parser.add_argument("--compare", type=Path, nargs="+", default=[], metavar="DIR")
    parser.add_argument(
        "--repeats", type=int, default=10, help="runs in each round (10 times more if no perturbations)"
    )
    parser.add_argument("--rounds", type=int, default=2, help="number of times to run everything")
    parser.add_argument("--run", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.run:
        return run_model(args.run, args.lmax, args.repeats, args.boost)

    trees = [*(path.resolve() for path in args.compare), Path(__file__).resolve().parents[1]]
    cases = [(name, tree, threads) for name in args.models for threads in args.threads for tree in trees]
    best = {}
    for _ in range(args.rounds):
        for case in cases:
            name, tree, threads = case
            run = fastest_run(tree, name, threads, args)
            if case not in best or run["total"] < best[case]["total"]:
                best[case] = run

    width = max(len(tree.name) for tree in trees) + 2
    print(f"Total time in ms for lmax={args.lmax}, boost={args.boost:g} (and speed-up)\n")
    print(f"{'':16}{'':{width}}" + "".join(f"{f'{n} threads':>15}" for n in args.threads))
    for name in args.models:
        for tree in trees:
            totals = [best[name, tree, threads]["total"] for threads in args.threads]
            digits = 2 if name in BACKGROUND_MODELS else 1
            print(f"{name:16}{tree.name:{width}}" + "".join(f"{t:8.{digits}f} ({totals[0] / t:4.1f})" for t in totals))
    models = [name for name in args.models if name in MODELS]
    for threads in sorted({args.threads[0], args.threads[-1]}) if models else []:
        print(f"\nTime in ms of each stage for threads={threads}\n")
        print(f"{'':16}{'':{width}}" + "".join(f"{stage:>15}" for stage in [*STAGES.values(), "other"]))
        for name in models:
            for tree in trees:
                run = best[name, tree, threads]
                times = [run.get(stage, 0) for stage in STAGES.values()]
                times.append(run["total"] - sum(times))
                print(f"{name:16}{tree.name:{width}}" + "".join(f"{t:15.1f}" for t in times))


if __name__ == "__main__":
    main()
