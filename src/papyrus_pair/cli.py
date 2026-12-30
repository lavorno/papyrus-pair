"""The command-line interface always requires both volume timestamps."""

from __future__ import annotations

import argparse
import csv
import json
import sys

from .io import transfer_csv, transfer_mesh
from .mapping import list_scans


def main(args=None):
    p = argparse.ArgumentParser(
        prog="papyrus-pair",
        description="Transfer XYZ points or TIFXYZ surfaces between matching Vesuvius Challenge reconstructions.",
    )
    sub = p.add_subparsers(dest="task", required=True)
    sub.add_parser("list", help="List matched volume timestamps")
    for task in ["points", "mesh"]:
        child = sub.add_parser(
            task,
            help="Transfer a CSV with x,y,z columns"
            if task == "points"
            else "Transfer a TIFXYZ coordinate grid",
        )
        child.add_argument("source", help="Fourteen-digit input volume timestamp")
        child.add_argument("target", help="Paired output volume timestamp")
        child.add_argument("input")
        child.add_argument("output", help="New, unused path")
        if task == "mesh":
            child.add_argument(
                "--drop-outside",
                action="store_true",
                help="Change points outside the target CT to holes and count them",
            )
    opts = p.parse_args(args)
    try:
        if opts.task == "list":
            print("Scroll       Original        December        Voxel pitch")
            for r in list_scans():
                print(f"{r['scroll']:<13}{r['original']:<16}{r['december']:<16}{r['um']:.3f} um")
            return 0
        fn = transfer_mesh if opts.task == "mesh" else transfer_csv
        extras = {"drop": opts.drop_outside} if opts.task == "mesh" else {}
        stats = fn(opts.input, opts.output, opts.source, opts.target, **extras)
        print(json.dumps(stats, indent=2))
        if stats["beyond_box"]:
            print(
                "Warning: some points are outside the fitted landmark box. Inspect the CT.",
                file=sys.stderr,
            )
        if stats["outside_target"]:
            print("Warning: dropped out-of-bounds vertices.", file=sys.stderr)
        return 0
    except (ValueError, ArithmeticError, OSError, csv.Error, KeyError, TypeError) as exc:
        p.error(str(exc))
