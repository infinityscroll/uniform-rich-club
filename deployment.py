"""Exercise the API against real graphs and exact enumerations."""

import json
from collections import Counter
from pathlib import Path

import networkx as nx

from dataset import hashes, read, strip
from exact import exact_curve
from normalize import cap
from normalize import rich_club_coefficient as rich


def main():
    checked = 0
    for G in nx.graph_atlas_g():
        if not G.number_of_edges():
            continue
        ref = exact_curve(G)[1]
        v = rich(G)
        assert v == {
            k: float(t["enrichment"]) if t["enrichment"] is not None else None
            for k, t in ref.items()
        }
        assert rich(G, normalized=False) == nx.rich_club_coefficient(
            G, normalized=False
        )
        checked += 1
    special = {
        (r["dataset"], r["id"])
        for r in json.loads(Path("summary.json").read_text())["flips"]
    }
    allstats = {}
    details = []
    for ds in hashes:
        stats = Counter()
        for i, G in read(ds):
            orig = nx.rich_club_coefficient(G, normalized=False)
            assert rich(G, normalized=False) == orig
            stats["graphs"] += 1
            p = cap(G)
            logp = p["log10_complete"]
            if logp is None:
                stats["impossible"] += 1
            elif logp < -12:
                stats["unlikely"] += 1
            else:
                stats["undetermined"] += 1
            if len(strip(G)) <= 12:
                c = rich(G)
                assert c.keys() == orig.keys()
                stats["exact"] += 1
                stats["undefined"] += int(None in c.values())
            if (ds, i) in special:
                assert all(c.values())
                seed = 909632 + len(details)
                sim = rich(G, seed=seed, mode="sample")
                assert c.keys() == sim.keys()
                details.append(
                    dict(dataset=ds, id=i, exact=c, sample=sim, seed=seed, **p)
                )
        allstats[ds] = stats
        print(ds, stats, flush=True)
    out = dict(atlas=checked, stats=allstats, special=details)
    Path("deployment.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
