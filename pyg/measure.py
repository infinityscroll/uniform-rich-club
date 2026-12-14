"""Measure the unmodified CPU swap loop from the pinned PyG PR.

Python 3.10+ and CPU PyTorch. The benchmark reads an optional pinned
work/augmentation.py, otherwise downloads the same revision in memory.
"""
import ast
import hashlib
import json
import platform
import statistics
import time
from itertools import repeat
from typing import Iterable, List, Tuple, Set
from urllib.request import urlopen

import torch
from proof import ROOT, endpoint, family


PLAN = json.loads((ROOT/'plan.json').read_text())
BLOCK_SIZE = 200


def load_swap(backend=torch):
    source = ROOT/'work/augmentation.py'
    if source.is_file():
        data = source.read_bytes()
    else:
        with urlopen(PLAN['source'], timeout=30) as stream:
            data = stream.read()
    if hashlib.sha256(data).hexdigest() != PLAN['sha256']:
        raise ValueError('Pinned source SHA-256 mismatch')
    functions = {n.name: n for n in ast.parse(data).body if isinstance(n, ast.FunctionDef)}
    assert 'num_swaps = 10 * num_edges' in ast.unparse(functions['degree_preserving_rewire'])
    # Run the inspected swap routine alone. No PyG import or wrapper emulation.
    unit = ast.Module(body=[functions['_swap_edges']], type_ignores=[])
    globals_ = dict(torch=backend, repeat=repeat, Iterable=Iterable, List=List, Tuple=Tuple, Set=Set)
    exec(compile(unit, PLAN['source'], 'exec'), globals_)
    return globals_['_swap_edges']


def partition(edges, n):
    """Only for simple undirected inputs in canonical edge orientation."""
    degree = [0]*n
    for a, b in edges:
        degree[a] += 1
        degree[b] += 1
    if n-1 not in degree:
        return edges, []
    active, forced = [], []
    for a, b in edges:
        if degree[a] == n-1 or degree[b] == n-1:
            forced.append((a,b))
        else:
            active.append((a,b))
    return active, forced


def retained(m, r, t):
    """Count both-active attempts exactly under ideal independent uniform draws."""
    if r == m:
        return t
    # Chunk as in PyG for bounded temporary memory. The two rank draws
    # conditional on both falling below r can be drawn afresh in _swap_edges.
    count = 0
    for start in range(0, t, 2**16):
        steps = min(2**16, t-start)
        pair = torch.randint(m, (2, steps), device='cpu')
        count += int((pair < r).all(dim=0).sum())
    return count


def draw(swap, edges, n, method):
    m = len(edges)
    if method == 'pr':
        swap(edges, 10*m, True, set(), n)
        return edges
    assert method in ('same_law', 'residual')
    active, forced = partition(edges, n)
    r = len(active)
    if r >= 2:
        t = retained(m, r, 10*m) if method == 'same_law' else 10*r
        swap(active, t, True, set(), n)
    return active + forced if forced else active


def main():
    torch.set_num_threads(1)
    swap = load_swap()
    total = PLAN['draws']
    assert total % BLOCK_SIZE == 0
    methods = PLAN['methods']
    metadata = dict(torch=str(torch.__version__), platform=platform.platform(),
                    python=platform.python_version(), machine=platform.machine(),
                    torch_threads=torch.get_num_threads(), source_sha256=PLAN['sha256'],
                    block_size=BLOCK_SIZE, plan_sha256=hashlib.sha256((ROOT/'plan.json').read_bytes()).hexdigest(),
                    script_sha256=hashlib.sha256((ROOT/'measure.py').read_bytes()).hexdigest())
    rows = []
    for c in PLAN['c']:
        states = family(c)
        lookup = {g:i for i,g in enumerate(states)}
        start = sorted(states[0])
        n, m = c+7, len(start)
        torch.manual_seed(PLAN['seed']+1000*c+999)
        times = {method:[] for method in methods}
        counts = {method:[0]*len(states) for method in methods}
        for method in methods:
            for _ in range(5):
                draw(swap, start.copy(), n, method)
        for block in range(total//BLOCK_SIZE):
            for turn in range(len(methods)):
                idx = (turn+block)%len(methods)
                method = methods[idx]
                torch.manual_seed(PLAN['seed']+1000*c+block*10+idx)
                ns = 0
                for _ in range(BLOCK_SIZE):
                    edges = start.copy()
                    tick = time.perf_counter_ns()
                    output = draw(swap, edges, n, method)
                    ns += time.perf_counter_ns()-tick
                    assert len(output)==m
                    counts[method][lookup[frozenset(output)]] += 1
                times[method].append(ns/BLOCK_SIZE/1000)
        for method in methods:
            expected = float(endpoint(11,110) if method=='residual' else endpoint(m,10*m))
            rate = counts[method][0]/total
            row = dict(c=c,n=n,m=m,method=method,draws=total,counts=counts[method],
                       observed=rate,expected=expected,
                       mc_standard_error=(expected*(1-expected)/total)**.5,
                       block_means_us=times[method],median_block_mean_us=statistics.median(times[method]),
                       mean_us=statistics.mean(times[method]))
            rows.append(row)
            print(c,method,counts[method][0],rate,expected,row['median_block_mean_us'],flush=True)
    (ROOT/'draws.json').write_text(json.dumps(dict(metadata=metadata,results=rows),indent=2)+'\n')


if __name__ == '__main__':
    main()
