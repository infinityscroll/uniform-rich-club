import json
from collections import Counter, defaultdict
from itertools import combinations
from math import comb, factorial, prod
from pathlib import Path

import networkx as nx

from audit import audit, evaluate
from dataset import seq, strip
from exact import distribution
from field import splits


def mobility(G):
    return sum(
        (not G.has_edge(u, x) and not G.has_edge(v, y))
        + (not G.has_edge(u, y) and not G.has_edge(v, x))
        for (u, v), (x, y) in combinations(G.edges, 2)
        if len({u, v, x, y}) == 4
    )


def main():
    expected = defaultdict(lambda: defaultdict(lambda: [0, 0]))
    graphs = 0
    for G in nx.graph_atlas_g():
        if len(strip(G)) != len(G):
            continue
        d = seq(G)
        cuts = splits(d)
        if not cuts:
            continue
        graphs += 1
        aut = sum(1 for _ in nx.isomorphism.GraphMatcher(G, G).isomorphisms_iter())
        lab = prod(factorial(m) for m in Counter(d).values())
        assert lab % aut == 0
        w = lab // aut
        move = mobility(G)
        for k in cuts:
            x = sum(min(G.degree(u), G.degree(v)) > d[k] for u, v in G.edges)
            r = expected[d, k][x]
            r[0] += w
            r[1] += w * move
    got = evaluate(list(expected))
    for pair, hist in expected.items():
        assert got[pair] == {i: tuple(v) for i, v in hist.items()}, pair
    small = []
    for line in Path("tasks.txt").read_text().splitlines():
        n, k, *d = map(int, line.split())
        if n <= 13:
            small.append((tuple(d), k))
    dual = {
        (d, k): (tuple(len(d) - 1 - i for i in d[::-1]), len(d) - k) for d, k in small
    }
    out = evaluate(small + list(dual.values()))
    for (d, k), pair in dual.items():
        h = comb(len(d) - k, 2) + sum(d[:k]) - sum(d) // 2
        assert out[pair] == {h - i: w for i, w in out[d, k].items()}
        oracle = distribution(d, d[k])
        assert {i: z for i, z in enumerate(oracle) if z} == {
            i: w[0] for i, w in out[d, k].items()
        }
    G = nx.disjoint_union(nx.complete_graph(5), nx.complete_graph(2))
    for j in range(4):
        r = audit(G)[0]
        assert r["threshold"] == 1 + j
        assert r["uniform"]["weight"] == 21 and r["success"]["weight"] == 180
        assert r["uniform"]["tail"] * 21 == r["success"]["tail"] * 9 == 1
        G.add_edges_from([(len(G), v) for v in G])
        G.add_node(len(G))
    assert not audit(nx.complete_graph(8))
    bits = (
        prod(comb(j, j // 2) for j in range(1, 17)) * comb(17, 2) * 17**2
    ).bit_length()
    stats = dict(
        atlas_graphs=graphs,
        atlas_tables=len(expected),
        complement_and_python=len(dual),
        bits=bits,
    )
    print(stats)
    Path("checks.json").write_text(json.dumps(stats, indent=2) + "\n")


if __name__ == "__main__":
    main()
