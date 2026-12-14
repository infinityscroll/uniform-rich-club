import json
import time
from pathlib import Path

from clubtest import calibrated_test
from dataset import hashes, read, seq, strip


def splits(d):
    return sorted(
        [j for j in range(2, len(d) - 1) if d[j - 1] > d[j]],
        key=lambda j: (abs(2 * j - len(d)), j),
    )


def row(name, i, G):
    H = strip(G)
    d = seq(H)
    cut = splits(d)
    return dict(
        dataset=name,
        id=i,
        n=len(G),
        m=G.number_of_edges(),
        core=len(d),
        degrees=d,
        splits=cut,
        obs=[
            sum(H.degree(u) > d[k] and H.degree(v) > d[k] for u, v in H.edges())
            for k in cut
        ],
    )


def main():
    census = []
    tasks = set()
    for name in hashes:
        for i, G in read(name):
            t = row(name, i, G)
            census.append(t)
            d = t["degrees"]
            if len(d) <= 17:
                for k in t["splits"]:
                    tasks.add((len(d), d, k))
    Path("inputs.jsonl").write_text("".join(json.dumps(v) + "\n" for v in census))
    Path("tasks.txt").write_text(
        "".join(" ".join(map(str, (n, k, *d))) + "\n" for n, d, k in sorted(tasks))
    )
    print(len(census), len(tasks), flush=True)
    start = time.monotonic()
    with Path("scans.jsonl").open("w") as out:
        for j, (name, i, G) in enumerate(
            (name, i, G) for name in hashes for i, G in read(name)
        ):
            t = census[j]
            assert (name, i) == (t["dataset"], t["id"])
            trial = dict(samples=0, stride=0, p_any_threshold=1, p_upper=[])
            if t["splits"]:
                H = strip(G)
                r = calibrated_test(H, target="0.02", seed=628157 + j)
                ds = t["degrees"]
                cuts = [ds[k] for k in t["splits"]]
                assert all(v["rms"]["upper"] <= 0.02 for v in r["curve"].values())
                assert [r["curve"][k]["edges"] for k in cuts] == t["obs"]
                trial = {
                    key: r[key]
                    for key in ("seed", "samples", "stride", "p_any_threshold")
                }
                trial.update(p_upper=[r["curve"][k]["p_upper"] for k in cuts])
            print(json.dumps(dict(dataset=name, id=i, **trial)), file=out, flush=True)
            if j % 100 == 99:
                print(j + 1, round(time.monotonic() - start, 2), flush=True)


if __name__ == "__main__":
    main()
