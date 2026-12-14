"""Exact trajectory checks for the fixed-input accuracy bounds."""

from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
from endtest import endpoint_test, correction, design
import networkx as nx
from exact import exact_curve


def finite():
    total = 0
    checks = 0
    # K(x,.)=(1/7)δx+(6/7)π, exactly at the post-stride norm assumed by correction.
    # Test the conditional MSE and all rejection thresholds by path enumeration.
    for ps in [(F(3, 4), F(1, 4)), (F(1, 7), F(3, 7), F(3, 7))]:
        for N in [4, 8]:
            for K in (0, 1, 3):
                for scores in (
                    list(range(len(ps))),
                    [int(i == 0) for i in range(len(ps))],
                ):
                    c, h = correction(N, K, len(set(scores)))
                    mass = [F(0)] * (N + 1)
                    for x, px in enumerate(ps):
                        tail = sum(
                            p for j, p in enumerate(ps) if scores[j] >= scores[x]
                        )
                        mse = F(0)
                        for ys in product(range(len(ps)), repeat=N):
                            weight = F(1)
                            a = x
                            for i, y in enumerate(ys):
                                z = F(1, 7 ** (1 if i else K))
                                weight *= (a == y) * z + (1 - z) * ps[y]
                                a = y
                            count = sum(scores[y] >= scores[x] for y in ys)
                            mass[count] += px * weight
                            mse += weight * (F(count, N) - tail) ** 2
                            total += 1
                        V = F(1, 3 * N)
                        assert mse <= V or (mse - V) ** 2 <= (1 / px - 1) * V / 49**K
                        checks += 1
                    assert sum(mass) == 1
                    for k in range(N + 1):
                        assert sum(mass[: k + 1]) <= F(k, N) + c
                        checks += 1
    return dict(conditional_paths=total, inequalities=checks)


def atlas():
    curves = 0
    graphs = nx.graph_atlas_g()
    for i, G in enumerate(graphs):
        row = endpoint_test(G, N=11, seed=i)
        ds = sorted((d for _, d in G.degree if d), reverse=True)
        count, truth = exact_curve(G)
        assert design(ds, 11)[0] >= count
        assert row["curve"].keys() == truth.keys()
        for k, r in row["curve"].items():
            assert r["edges"] == truth[k]["edges"]
            assert r["p"] >= r["raw"]
            curves += 1
    return dict(graphs=len(graphs), score_counts=curves)


if __name__ == "__main__":
    report = {
        "exact_chain_checks": finite(),
        "atlas_checks": atlas(),
    }
    Path("validation.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
