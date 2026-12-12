"""Enclose neutral beta settings for the certified direct and signed charts."""

import argparse
import json
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import partial
from pathlib import Path

from full import transfer
from line_windows import ROOT, Line, ctx, settings
from repeated_window_at import endpoints
from repetitions import Sheet
from window_at import controls, rational


def query(name, folder, arcs, values, with_decay):
    ctx.dps = 90
    line = Line(arcs / (name + ".bin"))
    sheet = Sheet(folder / (name + ".bin"), name, line.seam)
    transfer(line, sheet)
    row = endpoints(sheet, values, with_decay)
    row.update(closure=line.seam, lower_sign=-1, upper_sign=1)
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Four-control cube files")
    parser.add_argument(
        "--arcs", type=Path, required=True, help="Classical-line cube files"
    )
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument(
        "--decay",
        action="store_true",
        help="Include local attraction rates near both edges.",
    )
    parser.add_argument(
        "--id",
        nargs="+",
        help="One or more chart IDs, default all rows in windows.json.",
    )
    parser.add_argument(
        "--controls",
        nargs=3,
        type=rational,
        metavar=("alpha", "h0", "h1"),
        default=[Fraction(9), Fraction(-9, 7), Fraction(18, 7)],
    )
    args = parser.parse_args(
        [" " + v if re.match(r"^-[.0-9]", v) else v for v in sys.argv[1:]]
    )
    names = settings(ROOT / "results/chua-classical/windows.json")
    selected = args.id or sorted(names)
    if not set(selected).issubset(names):
        parser.error("Unknown chart ID")
    try:
        controls(args.controls)
        compute = partial(
            query,
            folder=args.folder,
            arcs=args.arcs,
            values=args.controls,
            with_decay=args.decay,
        )
        if args.jobs == 1:
            rows = [compute(name) for name in selected]
        else:
            with ProcessPoolExecutor(args.jobs) as pool:
                rows = list(pool.map(compute, selected))
    except (OSError, ValueError, TypeError, IndexError, KeyError) as err:
        parser.error(f"No certified result. Check controls and cube data ({err}).")
    except (ArithmeticError, AssertionError) as err:
        parser.error(
            f"No certified result. Interval verification failed ({str(err) or 'check the cube data'})."
        )
    print(json.dumps(rows, indent=2))
