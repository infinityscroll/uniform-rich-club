import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path


def outputs(inputs, rows):
    for line, resp in zip(inputs, rows):
        n, k, *d = map(int, line.split())
        h, l, off, size, *nums = resp.split()
        assert (int(h), int(l)) == (n, k)
        w = {
            int(off) + j: tuple(map(int, s.split(":")))
            for j, s in enumerate(nums)
            if s != "0:0"
        }
        assert all(z > 0 and b >= 0 for z, b in w.values())
        yield (tuple(d), k), w


def run(final=False):
    ts = Path("tasks.txt").read_text().splitlines()
    raw = Path("work/census.txt").read_text().splitlines()
    counts = dict(outputs(ts, raw))
    a = [json.loads(line) for line in Path("inputs.jsonl").read_text().splitlines()]
    scores = [json.loads(line) for line in Path("scans.jsonl").read_text().splitlines()]
    if final:
        assert len(counts) == len(ts) and len(scores) == len(a) == 2500
    stats = defaultdict(Counter)
    cases = []
    seen = {}
    check = []
    deltas = []
    noise = []
    for j, v in enumerate(a):
        name = v["dataset"]
        s = stats[name]
        s["graphs"] += 1
        d = tuple(v["degrees"])
        cut = v["splits"]
        if not cut:
            s["constant"] += 1
            continue
        if len(d) > 17:
            s["outside"] += 1
            continue
        if not all((d, k) in counts for k in cut):
            s["unfinished"] += 1
            continue
        s["evaluated"] += 1
        if j < len(scores):
            assert scores[j]["dataset"] == name and scores[j]["id"] == v["id"]
        crossed = set()
        for l, (k, x) in enumerate(zip(cut, v["obs"])):
            w = counts[d, k]
            assert x in w
            tot = sum(m for m, a1 in w.values())
            den = sum(a1 for m, a1 in w.values())
            if d in seen:
                assert (tot, den) == seen[d]
            seen[d] = (tot, den)
            if not den:
                assert tot == 1
                continue
            p = F(sum(m for i, (m, h) in w.items() if i >= x), tot)
            q = F(sum(h for i, (m, h) in w.items() if i >= x), den)
            s["splits"] += 1
            if j < len(scores):
                noise.append(scores[j]["p_upper"][l] - float(p))
            if p != q:
                s["affected"] += 1
            metric = dict(
                dataset=name,
                id=v["id"],
                n=v["n"],
                core=len(d),
                k_high=k,
                x=x,
                d=d,
                primary=l == 0,
                uniform=str(p),
                success=str(q),
                size=tot,
                total_mobility=den,
            )
            if (p <= F(1, 20)) != (q <= F(1, 20)):
                cases.append(metric)
                crossed.add("crossing")
                if l == 0:
                    crossed.add("primary")
            deltas.append((abs(p - q), metric))
            check.append(metric)
        for t in crossed:
            s[t] += 1
    print(len(counts), len(seen), stats)
    print("reversals", len(cases))
    print(*cases[:5], sep="\n")
    if deltas:
        print("largest diff", max(deltas, key=lambda v: v[0]))
    if noise:
        print(
            "rmse",
            (sum(x * x for x in noise) / len(noise)) ** 0.5,
            "max",
            max(map(abs, noise)),
        )
    if final:
        Path("summary.json").write_text(
            json.dumps(
                dict(
                    splits=len(deltas),
                    counts=stats,
                    flips=cases,
                    max_delta=max(deltas, key=lambda v: v[0])[1],
                    rmse=(sum(x * x for x in noise) / len(noise)) ** 0.5,
                ),
                indent=2,
            )
            + "\n"
        )
        Path("comparisons.jsonl").write_text(
            "".join(json.dumps(v) + "\n" for v in check)
        )


if __name__ == "__main__":
    import sys

    run("--final" in sys.argv)
