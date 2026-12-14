"""Degree-conditioned rich-club tests. Python 3.10+. See math.md for interpretation."""

from collections import Counter
from ctypes import CDLL, POINTER, byref, c_int, c_uint32, c_uint64
from functools import lru_cache
from math import comb, exp, log1p, sqrt
from pathlib import Path
from random import Random


@lru_cache(maxsize=1)
def _library():
    fn = CDLL(str(Path(__file__).with_name("trades.so"))).ranks
    p = POINTER(c_uint32)
    fn.argtypes = [c_uint32, c_uint32, p, c_uint32, c_uint64, c_uint64, p, p]
    fn.restype = c_int
    return fn


def edges_from(G):
    if G.is_directed() or G.is_multigraph():
        raise ValueError("Use a simple undirected graph")
    # Isolated vertices are fixed in every realization.
    index = {v: i for i, v in enumerate(v for v, d in G.degree if d)}
    if any(a == b for a, b in G.edges()):
        raise ValueError("loops are not supported")
    return len(index), [(index[a], index[b]) for a, b in G.edges()]


def python_path(n, edges, N, stride, seed):
    rng = Random(seed)
    pos = rng.randrange(N)
    out = [None] * N
    adj = [set() for _ in range(n)]
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)

    def score(rows):
        h = [0] * n
        for u, neighbors in enumerate(rows):
            for v in neighbors:
                if u < v:
                    h[min(len(neighbors), len(rows[v])) - 1] += 1
        for k in range(n - 1, 0, -1):
            h[k - 1] += h[k]
        return h

    out[pos] = score(adj)
    for side in (-1, 1):
        row = [a.copy() for a in adj]
        i = pos + side
        while 0 <= i < N:
            for _ in range(stride):
                u, v = rng.sample(range(n), 2)
                a, b = row[u], row[v]
                pool = (a ^ b) - {u, v}
                take = set(rng.sample(sorted(pool), len(pool & a)))
                for w in (pool & a) ^ take:
                    a.symmetric_difference_update((w,))
                    b.symmetric_difference_update((w,))
                    row[w].symmetric_difference_update((u, v))
            out[i] = score(row)
            i += side
    return pos, out


def path(G, N, stride, seed, native=True):
    if (
        any(type(x) is not int or not 0 <= x < 2**64 for x in (N, stride, seed))
        or not 1 <= N < 2**32
    ):
        raise ValueError("invalid path parameters")
    n, edges = edges_from(G)
    if n < 2:
        return 0, [[]] * N
    if not native:
        return python_path(n, edges, N, stride, seed)
    if n > 65535:
        raise ValueError("native engine supports up to 65535 active vertices")
    pairs = (c_uint32 * (2 * len(edges)))(*(u for e in edges for u in e))
    counts = (c_uint32 * (n * N))()
    pos = c_uint32()
    status = _library()(n, len(edges), pairs, N, stride, seed, byref(pos), counts)
    if status:
        raise ValueError(f"trade engine failed, status {status}")
    return pos.value, [counts[i : i + n] for i in range(0, len(counts), n)]


def rms_bounds(n, N, stride, *, support=None, gap_factor=2):
    """RMS error bounds at a fixed threshold under the uniform fixed-degree null.
    gap_factor 2 uses Short 2026. Set it to 1 to use only OpenAI 131.
    """
    if n < 0 or N < 1 or stride < 0 or gap_factor not in (1, 2):
        raise ValueError("invalid parameters")
    if n < 4:
        return dict(mid=0.0, upper=0.0)
    decay = exp(stride * log1p(-gap_factor / comb(n, 2)))
    inflation = 1 + 2 * sum((1 - i / N) * decay**i for i in range(1, N))
    collision = 1 / support if support is not None else 0
    mid = sqrt((1 - collision) * inflation / (6 * N))
    return dict(mid=mid, upper=min(1, 2 * mid))


def _support(degrees, k):
    """At most this many distinct edge totals are possible at threshold k."""
    vol = sum(degrees)
    high = [d for d in degrees if d > k]
    a, b = len(high), len(degrees) - len(high)
    lo = max(0, sum(high) - vol // 2, (sum(max(0, d - b) for d in high) + 1) // 2)
    hi = min(sum(min(d, a - 1) for d in high) // 2, vol // 2)
    return hi - lo + 1


def test(G, samples=2000, *, seed=None, stride=None, native=True):
    """Count the input among samples. p_upper tests a fixed threshold. p_any_threshold covers the scan.
    Enrichment uses a path mean, not an independent-uniform expectation.
    """
    n, _ = edges_from(G)
    if stride is None:
        stride = comb(n, 2)
    if seed is None:
        from secrets import randbits

        seed = randbits(64)
    pos, rows = path(G, samples, stride, seed, native)
    result = {
        "vertices": n,
        "samples": samples,
        "stride": stride,
        "seed": seed,
        "index": pos,
        "null_rms": rms_bounds(n, samples, stride),
        "curve": {},
        "p_any_threshold": 1.0,
    }
    degrees = sorted((d for _, d in G.degree if d), reverse=True)
    best = [samples] * samples
    if len(degrees) < 2:
        return result
    for k in range(degrees[1]):
        vals = [r[k] for r in rows]
        x = vals[pos]
        freq = Counter(vals)
        tails = {}
        run = 0
        for v in sorted(freq, reverse=True):
            run += freq[v]
            tails[v] = run
        ge = tails[x]
        gt = ge - freq[x]
        best = [min(b, tails[v]) for b, v in zip(best, vals)]
        total = sum(vals)
        result["curve"][k] = dict(
            edges=x,
            mean_edges=total / samples,
            enrichment=x * samples / total if total else None,
            p_upper=ge / samples,
            mid_rank=(gt + ge) / (2 * samples),
            rms=rms_bounds(n, samples, stride, support=_support(degrees, k)),
        )
    result["p_any_threshold"] = sum(b <= best[pos] for b in best) / samples
    return result


def plan(G, target="0.01", *, sharp=True):
    """Pick a fixed budget for a null RMS target on each individual upper rank.
    The target does not apply to enrichment, conditional error, or scan p-values.
    """
    from fractions import Fraction as F

    n, _ = edges_from(G)
    eps = F(str(target))
    if not 0 < eps <= 1:
        raise ValueError("target must be in (0,1]")
    degrees = sorted((d for _, d in G.degree if d), reverse=True)
    support = (
        max((_support(degrees, k) for k in range(degrees[1])), default=1)
        if n >= 4
        else 1
    )
    # At least two gap time units imply inflation <= 4/3 by exp(2)>7.
    stride = comb(n, 2) * (1 if sharp else 2) if support > 1 else 0
    need = F(8, 9) * (1 - F(1, support)) / eps**2
    samples = max(1, -(-need.numerator // need.denominator))
    return dict(samples=samples, stride=stride)


def calibrated_test(G, target="0.01", *, sharp=True, seed=None, native=True):
    """Use target to pick path parameters. A constant score can be handled in one draw."""
    design = plan(G, target, sharp=sharp)
    out = test(G, seed=seed, native=native, **design)
    if not sharp:
        n = out["vertices"]
        d = sorted((v for _, v in G.degree if v), reverse=True)
        out["null_rms"] = rms_bounds(
            n, design["samples"], design["stride"], gap_factor=1
        )
        for k, v in out["curve"].items():
            v["rms"] = rms_bounds(
                n,
                design["samples"],
                design["stride"],
                support=_support(d, k),
                gap_factor=1,
            )
    return out
