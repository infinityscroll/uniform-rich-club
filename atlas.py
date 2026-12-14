"""Labeled-uniform versus successful-swap means and tails by graph isomorphism orbit."""

import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import factorial, prod
from pathlib import Path

import networkx as nx
from clubtest import _support, test
from exact import count, distribution, exact_curve


def mobility(G):
    return sum(
        (not G.has_edge(u, x) and not G.has_edge(v, y))
        + (not G.has_edge(u, y) and not G.has_edge(v, x))
        for (u, v), (x, y) in combinations(G.edges, 2)
        if len({u, v, x, y}) == 4
    )


def main():
    assert nx.__version__ == "3.7"
    data = defaultdict(list)
    for i, G in enumerate(nx.graph_atlas_g()):
        d = dict(G.degree)
        ds = tuple(sorted(d.values(), reverse=True))
        aut = sum(1 for _ in nx.isomorphism.GraphMatcher(G, G).isomorphisms_iter())
        w = prod(factorial(f) for f in Counter(ds).values()) // aut
        vals = {
            k: sum(min(d[u], d[v]) > k for u, v in G.edges)
            for k in range(ds[1] if len(ds) > 1 else 0)
        }
        raw = (
            nx.rich_club_coefficient(G, normalized=False) if G.number_of_edges() else {}
        )
        assert set(raw) == set(vals)
        assert all(
            raw[k] == x / (sum(z > k for z in ds) * (sum(z > k for z in ds) - 1) // 2)
            for k, x in vals.items()
        )
        exact = exact_curve(G)
        for engine in (False, True):
            sampled = test(G, samples=8, seed=501 + i, native=engine)
            assert {k: v["edges"] for k, v in sampled["curve"].items()} == vals
            assert 1 / 8 <= sampled["p_any_threshold"] <= 1
        data[ds].append((w, mobility(G), vals, i, exact))
    pval = []
    biased = 0
    number = 0
    allk = 0
    largest = F(0)
    examples = []
    groups = 0
    for ds, v in data.items():
        N = sum(w for w, m, t, i, full in v)
        M = sum(w * m for w, m, t, i, full in v)
        assert N == count(tuple(x for x in ds if x))
        for k in v[0][2]:
            allk += 1
            expected = Counter()
            for w, m, t, i, full in v:
                expected[t[k]] += w
            actual = distribution(ds, k)
            assert expected == Counter({j: z for j, z in enumerate(actual) if z})
            assert len(expected) <= _support(tuple(x for x in ds if x), k)
            for _, _, t, _, (size, truth) in v:
                assert size == N and truth[k]["p_upper"] == F(
                    sum(z for j, z in expected.items() if j >= t[k]), N
                )
        if not M:
            continue
        groups += 1
        # Distinct nonempty threshold sets, recorded at the smallest threshold yielding each.
        for k in v[0][2]:
            if k > 0 and k not in ds:
                continue
            A = F(sum(w * t[k] for w, m, t, i, full in v), N)
            B = F(sum(w * m * t[k] for w, m, t, i, full in v), M)
            if not A:
                continue
            number += 1
            biased += int(A != B)
            gap = abs(A / B - 1)
            if gap > largest:
                largest = gap
                examples = []
            if gap == largest:
                examples.append(
                    dict(indices=[i for w, m, t, i, full in v], k=k, uniform=A, jump=B)
                )
            for w, m, t, i, full in v:
                x = t[k]
                a = F(sum(w for w, m, t, i, full in v if t[k] >= x), N)
                b = F(sum(w * m for w, m, t, i, full in v if t[k] >= x), M)
                if (a <= F(1, 20)) != (b <= F(1, 20)):
                    pval.append(
                        dict(index=i, k=k, degree=ds, observed=x, uniform=a, jump=b)
                    )
    res = dict(
        graphs=sum(map(len, data.values())),
        degree_lists=len(data),
        mobile_lists=groups,
        checked_distributions=allk,
        distinct_positive=number,
        different=biased,
        max_relative=largest,
        maximizers=examples,
        pvalue_crossings=pval,
    )
    assert res["graphs"] == 1253
    Path("atlas.json").write_text(json.dumps(res, indent=2, default=str) + "\n")
    print(res)


if __name__ == "__main__":
    main()
