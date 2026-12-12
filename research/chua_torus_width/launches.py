"""Recompute the launch archive from the equation solver, without table inputs."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor

from bounds import BETA, DISTANCE, LAMBDA, WIDTH
from design import EXAMPLES
from target import certify


def archive(rows):
    if [r["N"] for r in rows] != list(EXAMPLES):
        raise ValueError("Incomplete launch archive")
    return {
        "beta": BETA,
        "lambda": LAMBDA,
        "distance": list(DISTANCE),
        "width": list(WIDTH),
        "extra": rows,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    with ProcessPoolExecutor(args.jobs) as pool:
        print(json.dumps(archive(list(pool.map(certify, EXAMPLES))), indent=2))
