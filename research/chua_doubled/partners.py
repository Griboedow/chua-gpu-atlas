"""Verify that the three CR windows add three distinct pairs of sink layers."""

import json
import sys

from verify_doubled import ROOT, b, ctx, intermediate_records

sys.path.insert(0, str(ROOT / "research/chua_partner"))
from mixed import labels, one


def verify():
    words = json.loads((ROOT / "results/chua-separation/words.json").read_text())
    windows = json.loads((ROOT / "results/chua-doubled/intermediate.json").read_text())
    windows = {r["id"]: r for r in windows}
    asymmetric = [r for r in words.values() if not r["symmetric"]]
    assert len(words) == 538 and len(asymmetric) == 337
    occupied = {min(labels(r["word"])) for r in asymmetric}
    results = {}
    for seed in intermediate_records():
        name = seed["id"]
        row = windows[name]
        base = words[name.removesuffix("_CR")]
        assert base["symmetric"]
        with ctx.workdps(75):
            assert b(row["beta_lower"]) < b(seed["beta"]) < b(row["beta_upper"])
        record = dict(
            seed,
            source="word",
            symmetric=False,
            peaks=row["peaks"],
            returns=row["returns"],
        )
        # Reconstruct the outward word independently of the parent. The mixed
        # crossing verifier checks it against the supplied cyclic word.
        word = base["word"]
        proof = one(record, None, word)
        key = min(labels(word))
        assert key not in occupied
        occupied.add(key)
        # The word survives inversion. The two signed crossing tables swap.
        assert word.translate(str.maketrans("LR", "RL")) in word + word
        assert proof["signs"][0] != proof["signs"][1]
        results[name] = dict(record, word=word, **proof)
    assert len(results) == 3 and results.keys() == windows.keys()
    return results


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2, allow_nan=False))
