"""Endpoint rich-club test. See endpoint.md."""

from ctypes import CDLL, POINTER, c_int
from ctypes import c_uint32 as U
from ctypes import c_uint64 as Bits
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, inf, isqrt, nextafter, prod
from pathlib import Path
from secrets import randbits

from clubtest import _support, edges_from


def bound(ds):
    n, m = len(ds), sum(ds) // 2
    C = comb(n, 2)
    if 2 * m > C:
        return bound([n - 1 - d for d in ds])
    # For large graphs a cruder power-of-two bound avoids giant factorials.
    if m > 20000:
        return 1 << min(C, m * C.bit_length())
    B = factorial(2 * m) // ((1 << m) * factorial(m) * prod(factorial(d) for d in ds))
    return min(B, comb(C, m))


def radical(n):
    scale = 10**10
    r = isqrt(n * scale**2)
    return F(r + (r * r != n * scale**2), scale)


def up(q):
    return min(1.0, nextafter(float(q), inf))


@lru_cache(None)
def correction(N, K, L):
    # γ^stride ≤ 1/7, T=K*stride, q=0.
    K = min(K, 30)  # conservative lower bound, limits rational sizes
    a, b = radical(L - 1), L * radical(N) / 2
    v = F(1)
    best = (F(1), 0)
    for h in range(1, 65):
        v /= 7
        c = F(2 * h - 1, N) + a * (F(1, 2 * 7**K) + v) + b * v * v
        best = min(best, (c, h))
        if F(2 * h + 1, N) >= best[0]:
            break
    return best


def design(ds, N, sharp=True):
    C = comb(len(ds), 2)
    if len(ds) < 4:
        return 1, 0, 0
    B = bound(ds)
    K = burn_blocks(B, N)
    return B, K, C if sharp else 2 * C


def burn_blocks(B, N):
    target = (B - 1) * 3 * N**3
    # 49^K >= 3*N^3*(B-1) guarantees RMS² <= (1+1/N)/(3N).
    K = max(1, int(target.bit_length() / 5.61471))
    while 49**K < target:
        K += 1
    return K


def fixed_rms(N):
    return radical(N + 1) * radical(3) / (3 * N)


def plan(G, target="0.01", *, sharp=True):
    """Enough states for the corrected p, individually for any fixed threshold."""
    eps = F(str(target))
    if not 0 < eps <= 1:
        raise ValueError("target must be in (0,1]")
    n, _ = edges_from(G)
    if n > 65535:
        raise ValueError("unsupported size")
    ds = sorted((d for _, d in G.degree if d), reverse=True)
    B, _, stride = design(ds, 1, sharp)
    if B == 1:
        return dict(N=1, sharp=sharp)
    L = max((_support(ds, k) for k in range(ds[1])), default=1)
    if L <= 1:
        return dict(N=1, sharp=sharp)
    N = max(1, int(1 / (3 * eps**2)))
    while N < 2**32:
        K = burn_blocks(B, N)
        shift, _ = correction(N, K, L)
        if min(1, fixed_rms(N) + shift + F(1, 2**50)) <= eps:
            if K * stride >= 2**64:
                raise ValueError("burn too long")
            return dict(N=N, sharp=sharp)
        N = max(N + 1, N * 101 // 100)
    raise ValueError("target requires too many states")


def endpoint_test(G, N=5000, *, seed=None, sharp=True):
    n, edges = edges_from(G)
    if type(N) is not int or not 1 <= N < 2**32 or n > 65535:
        raise ValueError("unsupported size")
    if seed is None:
        seed = randbits(64)
    if type(seed) is not int or not 0 <= seed < 2**64:
        raise ValueError("invalid seed")
    ds = sorted((d for _, d in G.degree if d), reverse=True)
    B, K, stride = design(ds, N, sharp)
    if K * stride >= 2**64:
        raise ValueError("burn too long")
    rms = 0 if B == 1 else up(fixed_rms(N))
    out = dict(
        N=N,
        n=n,
        seed=seed,
        burn=K * stride,
        stride=stride,
        state_bound_bits=B.bit_length(),
        raw_fixed_rms=rms,
        curve={},
    )
    if n < 2:
        return out
    fn = CDLL(str(Path(__file__).with_name("endpoint.so"))).endpoint_counts
    P = POINTER(U)
    fn.argtypes = [U, U, P, U, Bits, Bits, Bits, P, P]
    fn.restype = c_int
    pairs = (U * (2 * len(edges)))(*(v for e in edges for v in e))
    counts, obs = (U * n)(), (U * n)()
    status = fn(n, len(edges), pairs, N, K * stride, stride, seed, counts, obs)
    if status:
        raise RuntimeError(status)
    for k in range(ds[1]):
        L = _support(ds, k)
        raw = F(counts[k], N)
        if B == 1 or L == 1:
            assert raw == 1
            c, h = F(0), 0
        else:
            c, h = correction(N, K, L)
        out["curve"][k] = dict(
            edges=obs[k],
            tail_count=counts[k],
            raw=float(raw),
            p=up(raw + c),
            shift=up(c) if c else 0.0,
            h=h,
            levels=L,
            p_fixed_rms=up(fixed_rms(N) + c + F(1, 2**50)) if c else 0.0,
        )
    return out
