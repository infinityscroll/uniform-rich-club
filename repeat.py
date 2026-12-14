"""Repeat the largest uncounted, failed cases with new seeds, original gap, and more states."""

import json, math, time
from pathlib import Path
from clubtest import calibrated_test
from dataset import hashes, read, strip, seq
from field import splits


def main():
    trial = {
        (v["dataset"], v["id"]): v
        for v in map(json.loads, Path("trial.jsonl").read_text().splitlines())
        if v["method"] == "sample" and v["networkx"] == "attempt_limit"
    }
    records = []
    started = time.monotonic()
    for ds in hashes:
        for i, G in read(ds):
            if (ds, i) not in trial:
                continue
            H = strip(G)
            d = seq(H)
            if len(d) <= 17:
                continue
            row = trial[ds, i]
            seed = row["seed"] + 1500030
            z = calibrated_test(H, target="0.01", sharp=False, seed=seed)
            u = next(iter(H))
            shift = G.degree(u) - H.degree(u)
            pairs = []
            for k in splits(d):
                t = d[k] + shift
                x = sum(min(G.degree(u), G.degree(w)) > t for u, w in G.edges)
                m = z["curve"][d[k]]
                p = x / (x - m["edges"] + m["mean_edges"])
                pairs.append(dict(t=t, first=row["uniform"][str(t)], second=p))
            records.append(
                dict(
                    dataset=ds,
                    id=i,
                    seed=seed,
                    N=z["samples"],
                    stride=z["stride"],
                    ratio=pairs,
                )
            )
            if len(records) % 10 == 0:
                print(len(records), round(time.monotonic() - started, 1), flush=True)
    errors = [abs(w["first"] - w["second"]) for r in records for w in r["ratio"]]
    assert len(records) == 71
    stats = dict(
        rows=len(records),
        thresholds=len(errors),
        rms=math.sqrt(sum(z * z for z in errors) / len(errors)),
        maximum=max(errors),
    )
    print(stats)
    Path("repeat.json").write_text(
        json.dumps(dict(stats=stats, results=records), indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
