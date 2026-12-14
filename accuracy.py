"""Fixed-input RMS for the serial path denominator and ratio. See method.md."""

from math import sqrt, log
from collections import Counter
from pathlib import Path
import json
from endtest import bound
from clubtest import plan
from dataset import read, hashes, seq, strip
from field import splits
from analyze import outputs
from fractions import Fraction


def factor(d, N):
    """Two-sided serial path at stride C with Short's gap, including center."""
    B = bound(d)
    if B == 1:
        return 0.0
    # sqrt(B-1) * 7^(-K) <= 1 / (3 N^2)
    y = (B - 1) * 9 * N**4
    K = max(1, int(log(y, 49)))
    while 49**K < y:
        K += 1
    return min(1.0, (2 * K - 1) / N + sqrt((N + 1) / (3 * N**2)))


def curve(G, target="0.02"):
    """Pointwise bounds for normalize.rich_club_coefficient(...,mode='sample').
    Keys are original thresholds for the distinct nontrivial splits.
    """
    H = strip(G)
    d = seq(H)
    cuts = splits(d)
    if not cuts:
        return {}
    N = plan(H, target=target)["samples"]
    delta = factor(d, N)
    u = next(iter(H))
    shift = G.degree(u) - H.degree(u)
    ans = {}
    for k in cuts:
        t = d[k] + shift
        x = sum(min(G.degree(v), G.degree(w)) > t for v, w in G.edges)
        y = sum(min(H.degree(v), H.degree(w)) > d[k] for v, w in H.edges)
        D = sum(d[:k])
        m = sum(d) // 2
        lo = max(0, D - m, (sum(max(0, a - (len(d) - k)) for a in d[:k]) + 1) // 2)
        hi = min(m, sum(min(a, k - 1) for a in d[:k]) // 2)
        assert 0 <= lo <= y <= hi
        L = x - y + lo
        rms = (hi - lo) * delta
        ans[t] = dict(
            mean_rms=rms, ratio_rms=rms * x / L**2 if L else None, lo=L, hi=x - y + hi
        )
    return ans


def main():
    tables = dict(
        outputs(
            Path("tasks.txt").read_text().splitlines(),
            Path("work/census.txt").read_text().splitlines(),
        )
    )
    trial = [json.loads(l) for l in Path("trial.jsonl").read_text().splitlines()]
    assert len(trial) == 2500
    idx = {(z["dataset"], z["id"]): z for z in trial}
    errors = Counter()
    series = {}

    def record(name, x):
        series.setdefault(name, []).append(x)

    details = []
    for ds in hashes:
        for i, G in read(ds):
            z = idx[ds, i]
            H = strip(G)
            d = seq(H)
            cuts = splits(d)
            assert (not cuts) == (z["method"] == "constant")
            if not cuts:
                assert all(t == 1 for t in z["uniform"].values())
                continue
            u = next(iter(H))
            shift = G.degree(u) - H.degree(u)
            bounds = curve(G)
            for k in cuts:
                t = d[k] + shift
                v = z["uniform"][str(t)]
                x = sum(min(G.degree(u), G.degree(w)) > t for u, w in G.edges)
                row = dict(
                    dataset=ds,
                    id=i,
                    t=t,
                    ratio=v,
                    method=z["method"],
                    stock=z["networkx"],
                )
                if z["method"] == "sample":
                    b = bounds[t]
                    row.update(b)
                    if b["ratio_rms"] is None:
                        errors["no_positive_floor"] += 1
                    else:
                        record("ratio_bound", b["ratio_rms"])
                if len(d) <= 17:
                    y = sum(min(H.degree(u), H.degree(w)) > d[k] for u, w in H.edges)
                    hist = tables[d, k]
                    den = sum(w for w, r in hist.values())
                    mean = Fraction(
                        sum((x - y + a) * w for a, (w, r) in hist.items()), den
                    )
                    exact = x / mean
                    row["truth"] = str(exact)
                    if z["method"] == "exact":
                        assert v == float(exact)
                        errors["exact_checked"] += 1
                    else:
                        err = abs(v - float(exact))
                        record("sample_error", err)
                        if z["networkx"] != "returned":
                            record("rescued_error", err)
                        assert b["lo"] <= float(mean) <= b["hi"]
                    if z["networkx"] == "returned":
                        base = abs(z["reported"][str(t)] - float(exact))
                        record("baseline_matched", base)
                        record("new_matched", abs(v - float(exact)))
                        if z["method"] == "sample":
                            record("baseline_sample_subset", base)
                            record("new_sample_subset", abs(v - float(exact)))
                details.append(row)

    def stats(v):
        v = sorted(v)
        return dict(
            n=len(v),
            rms=sqrt(sum(t * t for t in v) / len(v)),
            median=v[len(v) // 2],
            p95=v[int(0.95 * len(v))],
            maximum=v[-1],
        )

    summary = dict(counts=errors, series={k: stats(v) for k, v in series.items()})
    print(json.dumps(summary, indent=2))
    Path("accuracy.json").write_text(json.dumps(summary, indent=2) + "\n")
    Path("accuracy.jsonl").write_text("".join(json.dumps(z) + "\n" for z in details))


if __name__ == "__main__":
    main()
