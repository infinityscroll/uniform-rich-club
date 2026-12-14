"""Small exact graph and rank tests. No assertions may be disabled."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb

import networkx as nx
from atlas import mobility
from clubtest import calibrated_test, path, test
from exact import exact_curve


def rank_identity():
    # Collapse paths with identical atom counts. Propagate integer weights.
    # Transition kernel rho I + (1-rho) Pi has exact covariance factor rho^h.
    total = 0
    for m in (2, 3, 4):
        for weights in ([1] * m, list(range(1, m + 1))):
            S = sum(weights)
            p = [F(a, S) for a in weights]
            for a, b in [(0, 1), (2, 5), (19, 20), (1, 1)]:
                rho = F(a, b)
                for N in range(1, 7):
                    counts = Counter()
                    for samples in product(range(m), repeat=N):
                        val = weights[samples[0]]
                        for u, v in zip(samples, samples[1:]):
                            val *= a * S * int(u == v) + (b - a) * weights[v]
                        counts[tuple(samples.count(i) for i in range(m))] += val
                        total += 1
                    den = S * (b * S) ** (N - 1)
                    assert sum(counts.values()) == den
                    ave = 0
                    for ns, mass in counts.items():
                        q = [F(j, N) for j in ns]
                        L = R = x = 0
                        for h, j in zip(q, p):
                            z = x + h - j
                            D = (x + z) / 2
                            A = D * D + (h - j) ** 2 / 12
                            assert D * D <= A and z * z <= 4 * A
                            L += h * A
                            R += j * A
                            x = z
                        assert L == R and x == 0
                        ave += mass * L
                    infl = 1 + 2 * sum(F(N - i, N) * rho**i for i in range(1, N))
                    assert ave / den == infl * (1 - sum(x * x for x in p)) / (6 * N)
    print("Rank identity and exact spectral equality, weighted paths", total)


def family():
    for r in range(3, 13):
        g = nx.disjoint_union(nx.complete_graph(r), nx.complete_graph(2))
        f = g.copy()
        f.remove_edges_from([(0, 1), (r, r + 1)])
        f.add_edges_from([(0, r), (1, r + 1)])
        for i in range(2):
            assert mobility(g) == r * (r - 1) and mobility(f) == 2 * r - 2
            if r <= 7:
                n, x = exact_curve(g)
                assert n == r * (r - 1) + 1 and x[1 + i]["p_upper"] == F(1, n)
            for h in (f, g):
                h.add_edges_from((r + 2, x) for x in range(r + 2))
    print("Family with and without universal vertex, h = 3 through 12")


def implementations():
    for n in (0, 1, 2, 3, 4, 7, 63, 64, 65, 127, 128, 129):
        g = nx.gnp_random_graph(n, 0.26, seed=23)
        g.add_nodes_from(range(n + 7))
        g = nx.relabel_nodes(g, lambda j: ("v", j))
        for engine in (True, False):
            result = test(g, 31, seed=9, stride=17, native=engine)
            assert result == test(g, 31, seed=9, stride=17, native=engine)
            d = dict(g.degree())
            for k, row in result["curve"].items():
                assert row["edges"] == sum(min(d[u], d[v]) > k for u, v in g.edges())
                assert 0 <= row["mid_rank"] <= row["p_upper"] <= 1
                assert row["p_upper"] >= 1 / 31
            # Score all positions and require deterministic zero-stride behavior.
            pos, rows = path(g, 31, 0, 4, engine)
            assert 0 <= pos < 31 and all(s == rows[pos] for s in rows)
    for g in (
        nx.empty_graph(),
        nx.path_graph(4),
        nx.graph_atlas(745),
        nx.complete_graph(9),
    ):
        for sharp in (True, False):
            r = calibrated_test(g, "0.015", seed=11, sharp=sharp)
            assert all(v["rms"]["upper"] <= 0.015 for v in r["curve"].values())
    for bad in (nx.DiGraph([(0, 1)]), nx.MultiGraph([(0, 1)]), nx.Graph([(1, 1)])):
        try:
            test(bad, 1)
        except ValueError:
            pass
        else:
            raise AssertionError("accepted invalid graph")
    # In Atlas 145, a different rich count requires trading a high pair with
    # a lower vertex. Enumerate the exact probability for this graph below.
    g = nx.graph_atlas(145)
    x, y = (u for u, d in g.degree if d > 2)
    exact = F(0)
    for u, v in combinations(g.nodes, 2):
        A, B = set(g[u]), set(g[v])
        pool = (A ^ B) - {u, v}
        q = len(A & pool)
        for choice in combinations(pool, q):
            new = g.copy()
            for w in pool:
                new.remove_edge(u if w in A else v, w)
                new.add_edge(u if w in choice else v, w)
            assert dict(new.degree) == dict(g.degree)
            if not new.has_edge(x, y):
                exact += F(1, comb(len(g), 2) * comb(len(pool), q))
    z = 0
    for s in range(12000):
        i, w = path(g, 2, 1, s)
        z += int(w[1 - i][2] == 0)
    assert 0 < exact < 1 and abs(z / 12000 - exact) < 0.006
    print(
        "Engine checks and 12000 seeded one-step experiments",
        z,
        "vs exact probability",
        exact,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    rank_identity()
    family()
    implementations()
