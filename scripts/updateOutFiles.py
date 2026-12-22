#!/usr/bin/env python3
# -----------------------------------------------------------------------------
# Programmer(s): David J. Gardner @ LLNL
# -----------------------------------------------------------------------------
# SUNDIALS Copyright Start
# Copyright (c) 2025-2026, Lawrence Livermore National Security,
# University of Maryland Baltimore County, and the SUNDIALS contributors.
# Copyright (c) 2013-2025, Lawrence Livermore National Security
# and Southern Methodist University.
# Copyright (c) 2002-2013, Lawrence Livermore National Security.
# All rights reserved.
#
# See the top-level LICENSE and NOTICE files for details.
#
# SPDX-License-Identifier: BSD-3-Clause
# SUNDIALS Copyright End
# -----------------------------------------------------------------------------
# Script to update example output files for failed tests
#
# Example usage:
#   $ ./updateOutFiles.py ../build ../.
# -----------------------------------------------------------------------------


class colors:
    SUCCESS = "\033[92m"
    WARNING = "\033[93m"
    ERROR = "\033[91m"
    END = "\033[0m"


def print_success(msg):
    print(f"{colors.SUCCESS}{msg}{colors.END}")


def print_warning(msg):
    print(f"{colors.WARNING}{msg}{colors.END}")


def print_error(msg):
    print(f"{colors.ERROR}{msg}{colors.END}")


def prompt_yes_no(prompt):
    while True:
        try:
            response = input(prompt)
        except EOFError:
            return False

        answer = response.strip().lower()
        if answer in ("", "n", "no"):
            return False
        if answer in ("y", "yes"):
            return True

        print_warning("  Please answer yes or no (y/n).")


# -----------------------------------------------------------------------------
# main routine
# -----------------------------------------------------------------------------
def main():

    import argparse
    import os, shutil

    parser = argparse.ArgumentParser(description="Update output files")

    parser.add_argument("source", type=str, help="Full path of build directory to read files from")
    parser.add_argument(
        "destination", type=str, help="Full path of sundials location to write files to"
    )
    parser.add_argument("--log", "-l", type=str, help="Alternative path to failed test log")
    parser.add_argument("--all", "-a", action="store_true", help="Update all output files")
    parser.add_argument(
        "--interactive",
        "-i",
        action="store_true",
        help="Prompt before updating differing answer files",
    )
    parser.add_argument(
        "--copy",
        "-c",
        action="store_true",
        help="Copy file to destination if not found",
    )
    parser.add_argument("--verbose", "-v", action="count", default=0, help="Enable verbose output")

    # parse command line args
    args = parser.parse_args()

    # check inputs
    if not os.path.isdir(args.source):
        print_error(f"Error: could not find {args.source}")
        return -1

    if not os.path.isdir(args.destination):
        print_error(f"Error: could not find {args.destination}")
        return -1

    # check that the output directory exists
    output = os.path.join(args.source, "Testing", "output")
    if not os.path.isdir(output):
        print_error(f"Error: could not find {output}")
        return -1

    # create a list of output files for all tests run or just the failed tests
    output_files = []

    if args.all:
        # get names of all .out files
        for f in os.listdir(output):
            if f.endswith(".out"):
                output_files.append(f)
    else:
        if args.log:
            # Useful when running make test from a subdirectory as the failed test log
            # is created there instead of under to top level Testing directory
            failed = os.path.join(args.log, "Testing", "Temporary", "LastTestsFailed.log")
        else:
            failed = os.path.join(args.source, "Testing", "Temporary", "LastTestsFailed.log")
        if not os.path.isfile(failed):
            print_error(f"Error: could not find {failed}")
            return -1

        # extract test names from list and append .out
        with open(failed, "r") as f:
            for line in f:
                name = line.split(":", 1)[1].strip()
                # The log may come from an untrusted CI artifact
                if not name or "/" in name or "\\" in name:
                    print_error(f"Error: invalid test name {name!r} in {failed}")
                    return -1
                output_files.append(name + ".out")

    # if failed tests were found update the output files
    if output_files:
        num_output_files = len(output_files)
        paths = [
            os.path.join(args.destination, "examples"),
            os.path.join(args.destination, "test", "unit_tests"),
            args.destination,
        ]
        for idx, out_file in enumerate(output_files):
            source_file = os.path.join(output, out_file)
            if args.verbose > 0:
                print(f"[{idx + 1} of {num_output_files}] Test {out_file[:-4]}")
            if os.path.islink(source_file):
                print_error(f"Error: {source_file} is a symbolic link")
                return -1
            # Some tests do not have an output file (e.g., unit tests)
            if not os.path.isfile(source_file):
                print_warning(f"  Warning: did not find the output file {out_file}")
                continue
            if args.verbose > 1:
                print(f"  Searching for answer file {out_file}")
            found = False
            for p in paths:
                if not os.path.isdir(p):
                    continue
                if args.verbose == 2:
                    print(f"  Looking in {p}")
                for root, _, files in os.walk(p):
                    if args.verbose == 3:
                        print(f"  Looking in {root}")
                    if out_file in files:
                        destination_file = os.path.join(root, out_file)
                        found = True
                        if args.verbose == 1:
                            print(f"  Found file in {root}")
                        if args.verbose > 1:
                            print("  Found file")
                        should_copy = True
                        if args.interactive:
                            should_copy = prompt_yes_no(
                                f"  Update {destination_file} with {out_file}? [y/N]: "
                            )
                        if should_copy:
                            shutil.copy(source_file, destination_file)
                            if args.verbose > 0:
                                print_success(f"  Answer file updated")
                        else:
                            if args.verbose > 0:
                                print_success(f"  Answer file not updated")
                        break
                if found:
                    break
            if not found:
                print_warning(f"  Warning: did not find the answer file {out_file}")
                should_copy = args.copy
                destination_file = os.path.join(args.destination, out_file)
                if args.interactive:
                    should_copy = prompt_yes_no(f"  Copy {out_file} to {args.destination}? [y/N]: ")
                if should_copy:
                    print(f"  Copying {out_file} to {args.destination}")
                    shutil.copy(source_file, destination_file)


# -----------------------------------------------------------------------------
# run the main routine
# -----------------------------------------------------------------------------
if __name__ == "__main__":
    import sys

    sys.exit(main())
