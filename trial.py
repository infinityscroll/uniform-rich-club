"""Run both unmodified NetworkX and uniform rich-club normalization on every input."""

import json
import math
import os
import time
from collections import Counter
from multiprocessing import get_context
from pathlib import Path

import networkx as nx

from dataset import hashes, read, seq, strip
from field import splits
from normalize import cap, rich_club_coefficient


def run_case(args):
    ds, i, G, seed = args
    status = "returned"
    try:
        result = nx.rich_club_coefficient(G, seed=seed)
    except nx.NetworkXAlgorithmError as err:
        if "Maximum number of swap attempts" not in str(err):
            raise
        status = "attempt_limit"
        result = None
    except nx.NetworkXError as err:
        if "normalization failed" not in str(err):
            raise
        status = "zero_denominator"
        result = None
    new = rich_club_coefficient(G, seed=seed)
    assert new.keys() == nx.rich_club_coefficient(G, normalized=False).keys()
    assert all(v is None or (math.isfinite(v) and v >= 0) for v in new.values())
    d = seq(strip(G))
    info = cap(G)
    c = info["log10_complete"]
    if c is None or c < -12:
        assert status == "attempt_limit"
    return dict(
        dataset=ds,
        id=i,
        seed=seed,
        networkx=status,
        reported=result,
        method="constant" if not splits(d) else ("exact" if len(d) <= 12 else "sample"),
        uniform=new,
        **info,
    )


def main():
    assert nx.__version__ == "3.7"
    start = time.monotonic()
    jobs = [
        (ds, i, G, 420007 + 10000 * j + i)
        for j, ds in enumerate(hashes)
        for i, G in read(ds)
    ]
    with (
        get_context("spawn").Pool(int(os.environ.get("JOBS", 4))) as pool,
        Path("trial.jsonl").open("w") as f,
    ):
        for j, r in enumerate(pool.imap(run_case, jobs, chunksize=4), 1):
            print(json.dumps(r), file=f)
            if j % 100 == 0:
                f.flush()
                print(j, round(time.monotonic() - start, 1), flush=True)
    results = list(map(json.loads, Path("trial.jsonl").read_text().splitlines()))
    stats = {}
    for ds in hashes:
        a = [r for r in results if r["dataset"] == ds]
        stats[ds] = dict(
            status=Counter(r["networkx"] for r in a),
            uniform_undefined=sum(None in r["uniform"].values() for r in a),
            method={
                m: Counter(r["networkx"] for r in a if r["method"] == m)
                for m in ("constant", "exact", "sample")
            },
        )
    print(stats)
    Path("trial.json").write_text(json.dumps(stats, indent=2) + "\n")


if __name__ == "__main__":
    main()
