"""Necessary conditions for a strict sink in the four-parameter Chua atlas box."""

import argparse
import json
from itertools import groupby


def bounds(raw):
    w = "".join(raw.upper().split())
    if not w or set(w) - set("LR"):
        raise ValueError("use a nonempty cyclic sequence of L and R")
    j = len(w)
    result = {"J": j}
    if j < 3:
        return dict(result, excluded="at least three marks are required")
    start = next((i for i in range(j) if w[i] != w[i - 1]), None)
    if start is None:
        visits = max(2, (j + 3) // 4)
    else:
        runs = [sum(1 for _ in group) for _, group in groupby(w[start:] + w[:start])]
        if 1 in runs:
            return dict(result, excluded="isolated sign in a two-sided cyclic word")
        visits = sum(max(2, (r + 5) // 4) for r in runs)
    result.update(
        switches_min=2 * visits,
        switches_max=2 * j,
        switches_step=2,
        peaks_min=j,
        peaks_max=(63 * j - 1) // 2,
        period_strict_upper=59 * j,
        symmetry_compatible=(
            j % 2 == 0 and all(w[i] != w[i + j // 2] for i in range(j // 2))
        ),
        grazings_max=j - visits,
        contacts_max=2 * j,
        grazing_excluded=visits == j,
    )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("word")
    try:
        print(json.dumps(bounds(parser.parse_args().word), indent=2))
    except ValueError as exc:
        parser.error(str(exc))
