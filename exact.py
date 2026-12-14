"""Integer counts for small or structurally simple fixed-degree nulls. Exponential worst case."""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import comb

from clubtest import edges_from


def branches(d, r, other=()):
    """Eliminate one vertex, grouping remaining vertices by class and residual degree.
    Yield each pair of residual lists, same-class edges added, and label multiplicity.
    """
    if d == 0:
        yield r, other, 0, 1
        return
    if len(r) + len(other) < d:
        return
    blocks = []
    for a, t in ((r, 1), (other, 0)):
        for v, n in Counter(a).items():
            blocks.append((v, n, t))

    def go(b, c, p, q, added, m, rem):
        if c == 0:
            for v, n, t in blocks[b:]:
                if t:
                    p += (v,) * n
                else:
                    q += (v,) * n
            yield p, q, added, m
            return
        v, n, t = blocks[b]
        for i in range(max(0, c - (rem - n)), min(n, c) + 1):
            part = (v,) * (n - i) + ((v - 1,) * i if v > 1 else ())
            yield from go(
                b + 1,
                c - i,
                p + part if t else p,
                q if t else q + part,
                added + (i if t else 0),
                m * comb(n, i),
                rem - n,
            )

    yield from go(0, d, (), (), 0, 1, len(r) + len(other))


@cache
def count(r):
    if not r:
        return 1
    if r[0] == 1:
        return comb(len(r) - 1, 1) * count(r[2:])
    if r[0] >= len(r):
        return 0
    return sum(m * count(p) for p, _, _, m in branches(r[0], r[1:]))


@cache
def dist(r, other):
    if not r:
        return (count(other),)
    if r[0] >= len(r) + len(other):
        return ()
    out = []
    for p, q, a, m in branches(r[0], r[1:], other):
        t = dist(p, q)
        if len(out) < a + len(t):
            out.extend([0] * (a + len(t) - len(out)))
        for j, o in enumerate(t):
            out[j + a] += o * m
    return tuple(out)


def distribution(ds, k):
    ds = tuple(sorted((d for d in ds if d), reverse=True))
    r = tuple(d for d in ds if d > k)
    other = ds[len(r) :]
    # A sum over within-low edges differs from within-high by a constant.
    if len(r) > len(other):
        off = (sum(r) - sum(other)) // 2
        a = dist(other, r)
        if off >= 0:
            return (0,) * off + a
        assert not any(a[:-off])
        return a[-off:]
    return dist(r, other)


def exact_curve(G):
    """Return realization count and per-threshold rational values. Use only for small instances."""
    edges_from(G)
    deg = dict(G.degree())
    ds = tuple(sorted((x for x in deg.values() if x), reverse=True))
    if len(ds) < 2:
        return 1, {}
    n = count(ds)
    out = {}
    for k in range(ds[1]):
        b = distribution(ds, k)
        x = sum(min(deg[u], deg[v]) > k for u, v in G.edges())
        assert sum(b) == n and b[x] > 0
        s = sum(i * m for i, m in enumerate(b))
        out[k] = dict(
            edges=x,
            mean_edges=Fraction(s, n),
            enrichment=Fraction(x * n, s) if s else None,
            p_upper=Fraction(sum(b[x:]), n),
            mid_rank=Fraction(2 * sum(b[x:]) - b[x], 2 * n),
        )
    return n, out
