"""Uniform degree-conditioned alternative for NetworkX style rich-club curves."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import log

from audit import audit
from clubtest import calibrated_test, edges_from
from dataset import seq, strip
from field import splits


def cap(G, Q=100):
    """Theoretical upper bound on timely completion of one successful-switch sample.
    Report log10(probability) or None for impossible. See method.md.
    """
    if type(Q) is not int or Q < 1:
        raise ValueError("positive integer Q required")
    edges_from(G)
    H = strip(G)
    n = len(H)
    m = G.number_of_edges()
    if m < 2 or len(G) < 4:
        raise ValueError("swap preconditions not met")
    total = (2 * m) ** 2 - 2 * sum(d * d for v, d in G.degree) + 2 * m
    twice = 0
    for a, b in combinations(sorted(d for v, d in H.degree), 2):

        def product(e):
            t = max(0, a + b - 2 * e - (n - 2))
            return (a - e - t) * (b - e - t)

        twice += max(product(0), product(1))
    # Every move removes two disjoint edges, allowing up to two new pairings.
    edges = H.number_of_edges()
    bound = min(twice // 2, edges * (edges - 1) - sum(d * (d - 1) for v, d in H.degree))
    p = F(4 * bound, total)
    assert 0 <= p <= 1
    if not bound:
        return dict(max_moves=0, log10_complete=None)
    a = 0.1
    exponent = 0.0
    if p < F(1, 10):
        exponent = (
            -10
            * Q
            * m
            * (a * log(a / float(p)) + (1 - a) * log((1 - a) / (1 - float(p))))
            / log(10)
        )
    return dict(max_moves=bound, log10_complete=exponent)


def rich_club_coefficient(G, normalized=True, *, seed=None, target="0.02", mode="auto"):
    """NetworkX-compatible dict for a uniform null. Ratios with zero mean are undefined.
    mode='auto' uses exact graphs up to 12 residual nodes, otherwise Monte Carlo.
    mode='exact' forces enumeration, up to 17 nodes. mode='sample' forces serial ranks.
    The RMS target controls upper ranks only. It does not bound ratio error.
    """
    edges_from(G)
    if mode not in ("auto", "sample", "exact"):
        raise ValueError(mode)
    degrees = dict(G.degree())
    ds = sorted(degrees.values(), reverse=True)
    if len(ds) < 2:
        return {}
    H = strip(G)
    d = seq(H)
    means = {}
    if normalized and splits(d):
        shift = degrees[next(iter(H))] - H.degree(next(iter(H)))
        if mode == "exact" or (mode == "auto" and len(d) <= 12):
            for row in audit(G):
                means[row["threshold"] - shift] = row["uniform"]["mean"] - row["x"]
        else:
            r = calibrated_test(H, target=target, seed=seed)
            for k in splits(d):
                v = r["curve"][d[k]]
                means[d[k]] = v["mean_edges"] - v["edges"]
    # Walk thresholds from high to low. A forced part of the total stays fixed.
    xs = Counter(min(degrees[u], degrees[v]) for u, v in G.edges)
    cnt = Counter(ds)
    rem = Counter(d)
    out = {}
    x = h = b = 0
    for t in range(ds[0] - 1, -1, -1):
        x += xs[t + 1]
        h += cnt[t + 1]
        if means:
            b += rem[t + 1 - shift]
        if h < 2:
            continue
        if not normalized:
            out[t] = x / (h * (h - 1) // 2)
            continue
        delta = means.get(d[b], 0) if means and b < len(d) else 0
        mu = x + delta
        out[t] = float(x / mu) if mu else None
    return dict(reversed(list(out.items())))
