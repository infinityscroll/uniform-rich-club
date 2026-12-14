"""Small, independent checks for comparison.md. Pure standard library."""

from fractions import Fraction as F
from itertools import product
from math import comb
import json
from pathlib import Path


def majority():
    checked = 0
    for d in range(1, 11):
        coef = F(comb(2 * (d // 2), d // 2), 4 ** (d // 2))
        assert 2 * d * coef**2 >= 1
        # Last label is an inactive independent sign.
        for idx in range(d + 1):
            val = 0
            for signs in product((-1, 1), repeat=d + 1):
                s = sum(signs[:-1])
                val += ((s > 0) - (s < 0)) * signs[idx]
            assert F(val, 2 ** (d + 1)) == (coef if idx < d else 0)
            checked += 1
    return checked


def rotation():
    comparisons = 0
    for m in range(2, 8):
        for tau in range(m):
            for j in range(1, m - tau):
                d = m - tau - j
                indices = range(m)
                raw = list(indices[:d]) + list(indices[m - j :])
                shifted = list(indices[j + tau :]) + list(indices[:j])
                assert raw[-1] == m - 1 and shifted[-1] == j - 1
                assert abs(raw[-1] - raw[0]) == m - 1
                assert abs(shifted[-1] - shifted[0]) == tau + 1
                for scores in product(range(3), repeat=m):
                    for order in (raw, shifted):
                        A = sorted((scores[i] for i in order[:d]), reverse=True)
                        B = [scores[i] for i in order[d:]]
                        b = B[-1]
                        b_rank = sum(x >= b for x in B)
                        shortened = sum(x >= b for x in A) + b_rank
                        original = sum(x >= b for x in scores)
                        assert shortened <= original <= shortened + tau
                        for k in range(m + 1):
                            q = k - b_rank
                            rank_event = q >= d or (q >= 0 and A[q] < b)
                            assert rank_event == (shortened <= k)
                            comparisons += 1
    return comparisons


def separation(m):
    # r=1/4. This chain has α(h)<=r^h/4 and maximal correlation r^h.
    D = (m - 1).bit_length()
    best, tau = min(
        (t / m + 2 ** (-D) + (2 * D + 1) * (2 * m) ** 0.5 * 0.25 ** (t + 1), t)
        for t in range(min(m, 100))
    )
    return dict(m=m, D=D, tau=tau, alpha_upper=best, raw_switch_lower=1 - 2 / m)


if __name__ == "__main__":
    out = dict(
        sign_checks=majority(),
        rank_checks=rotation(),
        separation=[separation(m) for m in (128, 1024, 16384, 1048576)],
    )
    print(json.dumps(out, indent=2))
    Path("challenge.json").write_text(json.dumps(out, indent=2) + "\n")
