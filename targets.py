"""Follow-up runs on observed discrepancies and three larger networks."""

import json
from fractions import Fraction as F
from pathlib import Path

import networkx as nx

from audit import audit
from dataset import hashes, read, seq, strip
from endtest import endpoint_test
from field import splits


def main():
    assert nx.__version__ == "3.7"
    target = {
        (t["dataset"], t["id"]): t
        for t in json.load(open("summary.json"))["flips"]
        if t["primary"]
    }
    large = [
        r
        for r in map(json.loads, Path("inputs.jsonl").read_text().splitlines())
        if r["core"] > 17 and r["splits"]
    ]
    others = {
        (r["dataset"], r["id"])
        for r in [max(large, key=lambda v: v["core"])]
        + [next(v for v in large if v["dataset"] == ds) for ds in hashes]
    }
    rows = []
    for a, ds in enumerate(hashes):
        for i, G in read(ds):
            key = ds, i
            if key not in target and key not in others:
                continue
            H = strip(G)
            d = seq(H)
            t = d[splits(d)[0]]
            seed = 102476 + a * 10000 + i
            row = dict(
                dataset=ds, id=i, n=len(G), core=len(d), threshold_core=t, seed=seed
            )
            if key in target:
                r = audit(G)[0]
                ref = target[key]
                assert (
                    str(r["uniform"]["tail"]) == ref["uniform"]
                    and str(r["success"]["tail"]) == ref["success"]
                )
                row["exact"] = r
                try:
                    ratios = nx.rich_club_coefficient(G, seed=seed)
                    row["networkx"] = ratios[r["threshold"]]
                except (nx.NetworkXAlgorithmError, nx.NetworkXError) as err:
                    row["networkx"] = str(err)
            z = endpoint_test(H, N=100000 if key in target else 5000, seed=seed)
            score = z.pop("curve")[t]
            row.update(z, score=score)
            if key in target:
                assert score["edges"] == ref["x"]
                row["error"] = score["raw"] - float(F(ref["uniform"]))
            print(
                ds,
                i,
                row.get("networkx", "large"),
                score["raw"],
                score["p"],
                score["p_fixed_rms"],
                flush=True,
            )
            rows.append(row)
    assert len(rows) == len(target) + len(others)
    Path("targets.json").write_text(json.dumps(rows, indent=2, default=str) + "\n")


if __name__ == "__main__":
    main()
