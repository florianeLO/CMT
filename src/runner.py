#!/usr/bin/env python3
"""Compilation of the C programs and execution of one scenario.

Both C programs take all their file names as arguments, so no file has to be
copied or renamed to run them.
"""
import csv
import subprocess

from constants import BIN, BUBBLE_EXE, COEFFICIENTS, SRC, TISSUES_EXE

CFLAGS = ["-O2", "-Wall", "-Wextra"]


def build(verbose=True):
    """Compile src/tissues.c and src/bubble.c into bin/."""
    BIN.mkdir(exist_ok=True)
    for source, exe in ((SRC / "tissues.c", TISSUES_EXE), (SRC / "bubble.c", BUBBLE_EXE)):
        if verbose:
            print(f"gcc {source.name} -> {exe.relative_to(BIN.parent)}")
        subprocess.run(["gcc", *CFLAGS, "-o", str(exe), str(source), "-lm"], check=True)


def summary_path_for(output_path):
    """Path of the indicator file the C program writes next to its output."""
    return output_path.with_name(f"{output_path.stem}_summary.csv")


def run_tissues(profile_path, output_path):
    """Run the 16-compartment model on one dive profile."""
    subprocess.run([str(TISSUES_EXE), str(profile_path), str(COEFFICIENTS),
                    str(output_path), str(summary_path_for(output_path))],
                   check=True, stdout=subprocess.DEVNULL)
    return output_path


def run_bubble(tissues_path, output_path, initial_radius_um=None):
    """Run the bubble model on the output of run_tissues."""
    command = [str(BUBBLE_EXE), str(tissues_path), str(output_path),
               str(summary_path_for(output_path))]
    if initial_radius_um is not None:
        command.append(f"{initial_radius_um:g}")
    subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
    return output_path


def read_summary(output_path):
    """Read the single-line indicator file of an output."""
    return read_csv(summary_path_for(output_path))[0]


def read_csv(path):
    """Read an output file and return its rows, with the values as floats."""
    with open(path, newline="") as f:
        return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)]


def write_csv(path, rows):
    """Write a list of dictionaries to a CSV file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
