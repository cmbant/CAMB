"""
Time standard models for different numbers of threads, showing where the time is spent, optionally comparing with other
CAMB versions. Also times calculating only the background and thermal history, and finding H0 from thetastar. The fastest
and the median of a number of runs are given (after one that is not timed, as it precomputes Bessel functions etc.), and
the versions are run in turn so that changes in the load of the computer affect all of them. The stages are timed in
separate runs, as the messages giving them have some overhead.

With many threads, times can depend strongly on how OpenMP threads wait for work, e.g. in virtual machines it can be much
faster with the environment variable GOMP_SPINCOUNT=0 (or OMP_WAIT_POLICY=passive), which is used if set.

Usage: python scripts/benchmark.py [--lmax 4500] [--boost 2] [--threads 1 4 8] [--models flat closed] [--compare DIR ...]
where each DIR is another CAMB source directory in which it has been built (python setup.py make).
"""

import argparse
import os
import re
import statistics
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


def run_model(name, lmax, repeats, boost, stages):
    """Run in a process that imports the CAMB version to use, printing the time of each run (after any DebugMsgs times)"""
    import camb

    background = name in BACKGROUND_MODELS
    if background:
        repeats *= 10  # as these are fast
    if stages:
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


def run_times(tree, name, threads, args, stages=False):
    """Times in ms of each run, including those of its stages if required"""
    command = [sys.executable, __file__, "--run", name, "--lmax", str(args.lmax), "--repeats", str(args.repeats)]
    command += ["--boost", str(args.boost)] + (["--stages"] if stages else [])
    env = os.environ | {"PYTHONPATH": str(tree), "OMP_NUM_THREADS": str(threads)}
    if stages:
        # otherwise gfortran buffers its messages when piped, so they are not in order with the times printed by python
        env["GFORTRAN_UNBUFFERED_PRECONNECTED"] = "y"
    output = subprocess.run(command, env=env, check=True, stdout=subprocess.PIPE, text=True).stdout
    runs = [{}]
    for stage, seconds in re.findall(r"Tim(?:e|ing) for (.+?): +(\S+)", output):
        stage = STAGES.get(stage, stage)
        runs[-1][stage] = runs[-1].get(stage, 0) + float(seconds) * 1000
        if stage == "total":
            runs.append({})
    runs = runs[1:-1]  # the first is not timed, and the last is empty
    if stages and any("evolution" not in run for run in runs):
        raise RuntimeError("Missing stage times: CAMB messages are not in order with the total times")
    return runs


def available_cpus():
    """Number of logical CPUs that can be used, allowing for any CPU limit of a (cgroup v2) Linux container"""
    cpus = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count()
    try:
        quota, period = Path("/sys/fs/cgroup/cpu.max").read_text().split()
    except OSError:
        return cpus
    return cpus if quota == "max" else max(1, min(cpus, int(quota) // int(period)))


def main():
    cores = available_cpus()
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
    parser.add_argument("--stages", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.run:
        return run_model(args.run, args.lmax, args.repeats, args.boost, args.stages)

    trees = [*(path.resolve() for path in args.compare), Path(__file__).resolve().parents[1]]
    cases = [(name, tree, threads) for name in args.models for threads in args.threads for tree in trees]
    stage_threads = sorted({min(args.threads), max(args.threads)})
    totals = {case: [] for case in cases}
    staged = {case: [] for case in cases if case[0] in MODELS and case[2] in stage_threads}
    for _ in range(args.rounds):
        for case in cases:
            name, tree, threads = case
            totals[case] += [run["total"] for run in run_times(tree, name, threads, args)]
            if case in staged:
                staged[case] += run_times(tree, name, threads, args, stages=True)

    width = max(len(tree.name) for tree in trees) + 2
    settings = [f"{key}={value}" for key, value in os.environ.items() if key.startswith(("OMP_", "GOMP_", "KMP_"))]
    settings = [setting for setting in settings if not setting.startswith("OMP_NUM_THREADS=")]
    print(f"{cores} available logical CPUs; {' '.join(settings) or 'default OpenMP settings'}")
    for label, statistic in [("Fastest", min), ("Median", statistics.median)]:
        print(f"\n{label} total time in ms for lmax={args.lmax}, boost={args.boost:g} (and speed-up)\n")
        print(f"{'':16}{'':{width}}" + "".join(f"{f'{n} threads':>15}" for n in args.threads))
        for name in args.models:
            for tree in trees:
                times = [statistic(totals[name, tree, threads]) for threads in args.threads]
                digits = 2 if name in BACKGROUND_MODELS else 1
                print(
                    f"{name:16}{tree.name:{width}}" + "".join(f"{t:8.{digits}f} ({times[0] / t:4.1f})" for t in times)
                )
    models = [name for name in args.models if name in MODELS]
    for threads in stage_threads if models else []:
        print(f"\nTime in ms of each stage in the median run with DebugMsgs, threads={threads}\n")
        print(f"{'':16}{'':{width}}" + "".join(f"{stage:>15}" for stage in [*STAGES.values(), "other"]))
        for name in models:
            for tree in trees:
                runs = sorted(staged[name, tree, threads], key=lambda run: run["total"])
                run = runs[len(runs) // 2]
                times = [run.get(stage, 0) for stage in STAGES.values()]
                times.append(run["total"] - sum(times))
                print(f"{name:16}{tree.name:{width}}" + "".join(f"{t:15.1f}" for t in times))


if __name__ == "__main__":
    main()
