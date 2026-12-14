"""Exact diagnostics for small residual degree classes."""

import subprocess
from fractions import Fraction as F
from pathlib import Path

from analyze import outputs
from clubtest import edges_from
from dataset import seq, strip
from field import splits


def evaluate(pairs):
    tasks = [" ".join(map(str, (len(d), k, *d))) for d, k in pairs]
    if not tasks:
        return {}
    result = subprocess.run(
        [str(Path(__file__).with_name("census").resolve())],
        input="\n".join(tasks) + "\n",
        text=True,
        capture_output=True,
        check=True,
    )
    lines = result.stdout.splitlines()
    if len(lines) != len(tasks):
        raise RuntimeError("missing histogram")
    return dict(outputs(tasks, lines))


def audit(G):
    """Primary first. Returns only splits with at least two unforced vertices per side."""
    edges_from(G)
    H = strip(G)
    d = seq(H)
    cuts = splits(d)
    if not cuts:
        return []
    if len(d) > 17:
        raise ValueError(
            "more than 17 residual vertices, use calibrated_test or endpoint_test"
        )
    shifts = {G.degree(v) - H.degree(v) for v in H}
    assert len(shifts) == 1
    change = shifts.pop()
    counts = evaluate([(d, k) for k in cuts])
    rows = []
    for k in cuts:
        t = d[k] + change
        x = sum(min(G.degree(u), G.degree(v)) > t for u, v in G.edges)
        offset = x - sum(min(H.degree(u), H.degree(v)) > d[k] for u, v in H.edges)
        hist = {i + offset: w for i, w in counts[d, k].items()}
        assert x in hist
        row = dict(threshold=t, k_high_core=k, x=x, hist=hist)
        for j, label in enumerate(("uniform", "success")):
            den = sum(w[j] for w in hist.values())
            if den == 0:
                row[label] = None
                continue
            mean = F(sum(i * w[j] for i, w in hist.items()), den)
            row[label] = dict(
                weight=den,
                mean=mean,
                ratio=F(x) / mean if mean else None,
                tail=F(sum(w[j] for i, w in hist.items() if i >= x), den),
            )
        rows.append(row)
    return rows
