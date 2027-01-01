"""Run the .ini files made by CAMB_test_files.py and compare the results to the CAMB_test_outputs repository."""

import argparse
import os
import subprocess
import tempfile

import CAMB_test_files as test_files

DEFAULT_WORK_DIR = os.path.join(test_files.REPO_ROOT, "fortran", "testfiles")


def build_parser():
    parser = argparse.ArgumentParser(description="Run the CAMB text-output regression tests from Python")
    parser.add_argument(
        "ini_dir", metavar="work_dir", nargs="?", default=DEFAULT_WORK_DIR, help="working directory for generated inis"
    )
    test_files.add_option(
        parser, "reference_dir", help="reference CAMB_test_outputs directory, or its test_outputs subdirectory"
    )
    test_files.add_option(parser, "skip_diff", action="store_true", help="skip comparing against references")
    test_files.add_option(
        parser,
        "keep_reference",
        action="store_true",
        help="keep the cloned reference in the system temporary directory, and use it again if already there",
    )
    test_files.add_option(
        parser,
        "reference_repo",
        default="https://github.com/cmbant/CAMB_test_outputs.git",
        help="repository to clone when reference outputs are needed",
    )
    test_files.add_option(
        parser,
        "reference_branch",
        default="v2.1.0",
        help="branch or tag to clone from the reference output repository",
    )
    test_files.add_common_options(parser)
    return parser


def clone_reference_outputs(args):
    if args.keep_reference:
        name = f"CAMB_test_outputs_{args.reference_branch.replace('/', '_')}"
        reference_root = os.path.join(tempfile.gettempdir(), name)
        if os.path.exists(reference_root):
            print(f"Using existing reference outputs in {reference_root}")
            return reference_root
    else:
        reference_root = os.path.join(args.ini_dir, "CAMB_test_outputs")
        if os.path.exists(reference_root):
            test_files.remove_tree(reference_root)
    command = ["git", "clone", "--branch", args.reference_branch, "--depth=1", args.reference_repo, reference_root]
    subprocess.run(command, check=True)
    return reference_root


def main(argv=None):
    args = build_parser().parse_args(argv)
    test_files.set_paths(args)
    args.make_ini = True
    args.no_run_test = args.boosted_reference = False
    if result := test_files.run_tests(args):
        return result
    if args.skip_diff:
        return 0

    cloned_reference = None if args.reference_dir else clone_reference_outputs(args)
    try:
        reference_dir = os.path.abspath(args.reference_dir or cloned_reference)
        test_outputs = os.path.join(reference_dir, "test_outputs")
        args.diff_to = test_outputs if os.path.isdir(test_outputs) else reference_dir
        return test_files.run_diff(args)
    finally:
        if cloned_reference and not args.keep_reference:
            test_files.remove_tree(cloned_reference)


if __name__ == "__main__":
    raise SystemExit(main())
