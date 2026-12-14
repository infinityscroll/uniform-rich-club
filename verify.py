"""Validate archive contents or compare regenerated results, including floating point tolerances."""

import sys
import hashlib
import math
import json
from collections import Counter
from pathlib import Path


def compare(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k, v in a.items():
            compare(v, b[k])
    elif isinstance(a, list):
        assert len(a) == len(b)
        for x, y in zip(a, b):
            compare(x, y)
    elif isinstance(a, float):
        assert math.isclose(a, b, abs_tol=1e-13, rel_tol=1e-13), (a, b)
    else:
        assert a == b, (a, b)


def check(p):
    baseline = Path("expected") / p
    if str(p).endswith(".jsonl"):
        for a, b in zip(open(p), open(baseline), strict=True):
            compare(json.loads(a), json.loads(b))
    elif str(p).endswith(".json"):
        compare(json.loads(Path(p).read_text()), json.loads(baseline.read_text()))
    else:
        assert Path(p).read_bytes() == baseline.read_bytes(), p


def sanity():
    trial = list(map(json.loads, Path("trial.jsonl").read_text().splitlines()))
    meta = list(map(json.loads, Path("inputs.jsonl").read_text().splitlines()))
    assert len(trial) == len(meta) == 2500
    counts = Counter()
    classes = set()
    for a, b in zip(trial, meta, strict=True):
        assert (a["dataset"], a["id"]) == (b["dataset"], b["id"])
        assert a["uniform"] and all(
            v is not None and math.isfinite(v) for v in a["uniform"].values()
        )
        if a["networkx"] == "attempt_limit":
            counts[a["method"]] += 1
            if a["method"] != "constant":
                classes.add(tuple(b["degrees"]))
        else:
            assert a["networkx"] == "returned" and a["reported"] is not None
    assert counts == dict(constant=974, exact=211, sample=123)
    assert len(classes) == 146
    print("2,500 complete outputs. NetworkX attempt limits by method", dict(counts))
    assert sum(r["max_moves"] == 0 for r in trial) == 939
    assert (
        sum(
            r["log10_complete"] is not None and r["log10_complete"] < -12 for r in trial
        )
        == 87
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if len(sys.argv) == 1:
        for line in Path("SHA256SUMS").read_text().splitlines():
            h, p = line.split("  ")
            assert hashlib.sha256(Path(p).read_bytes()).hexdigest() == h, p
        print("Archive hashes checked")
    else:
        for x in sys.argv[1:]:
            check(x)
    sanity()
