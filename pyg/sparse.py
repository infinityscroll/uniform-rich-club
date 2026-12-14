"""A connected, sparse extension of the 21-state test with plentiful valid swaps."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path
import hashlib
import json

from proof import ROOT, endpoint, family, transitions
from measure import PLAN, load_swap, retained, torch


CONFIG = json.loads((ROOT/'sparse_plan.json').read_text())
FORCED = frozenset([(0,1)] + [(a,b) for a in range(2) for b in range(2,9)])
CORES = [g-FORCED for g in family(2)]
CORE_IDS = {g:i for i,g in enumerate(CORES)}
BASE = [transitions(g) for g in CORES]


def leaf_edges(L, set0):
    return frozenset((0 if j in set0 else 1, j) for j in range(9,9+2*L))


def validate(edges, L):
    n = 9+2*L
    g = frozenset(edges)
    assert len(edges)==len(g)==26+2*L and FORCED <= g
    degrees = Counter(j for edge in g for j in edge)
    assert [degrees[i] for i in range(n)]==[L+8]*2+[6]*5+[3]*2+[1]*(2*L)
    core = frozenset((a,b) for a,b in g if 2<=a<b<9)
    leaves = g-FORCED-core
    assert len(leaves)==2*L and all(a<2 and b>=9 for a,b in leaves)
    return CORE_IDS[core]


def check_product(L, all_allocations):
    m = 26+2*L
    leaf_sets = combinations(range(9,9+2*L),L) if all_allocations else [range(9,9+L)]
    rows = 0
    for leaf_set in leaf_sets:
        leaves = leaf_edges(L,set(leaf_set))
        leaf_neighbors = []
        for a,x in leaves if all_allocations else []:
            if a: continue
            for b,y in leaves:
                if not b: continue
                updated = (leaves-{(0,x),(1,y)})|{(1,x),(0,y)}
                leaf_neighbors.append(updated)
        if all_allocations:
            assert len(set(leaf_neighbors)) == L*L
        for i,core in enumerate(CORES):
            g = FORCED | leaves | core
            assert validate(g,L)==i
            # The uncompressed full graph transition table. Avoid retaining
            # L^2 complete 732-edge graphs at once in the larger case.
            if all_allocations:
                actual = transitions(g)
                expected = Counter({FORCED|leaves|h:w for h,w in BASE[i].items()})
                expected[g] += m*m-121-L*L
                expected.update(FORCED|other|core for other in leaf_neighbors)
                assert actual==expected
            else:
                # Count by core state using the actual permitted edge pairings.
                core_moves = Counter()
                leaf_moves = 0
                for (a,b),(u,v) in combinations(g,2):
                    if a==u or b==u or a==v or b==v: continue
                    for c,d in ((u,v),(v,u)):
                        x = (a,c) if a<c else (c,a)
                        if x in g: continue
                        y = (b,d) if b<d else (d,b)
                        if y in g: continue
                        if (a,b) in leaves and (u,v) in leaves:
                            assert x[0]<2 and x[1]>=9 and y[0]<2 and y[1]>=9
                            leaf_moves += 1
                        else:
                            assert (a,b) in core and (u,v) in core
                            core_moves[(core-{(a,b),(u,v)})|{x,y}] += 1
                assert leaf_moves==L*L
                core_moves[core] = 121-sum(core_moves.values())
                assert core_moves==BASE[i]
            rows += 1
    return rows


def main():
    torch.set_num_threads(1)
    swap = load_swap()
    L = CONFIG['L']
    m, n = 26+2*L, 9+2*L
    full = sorted(FORCED|CORES[0]|leaf_edges(L,set(range(9,9+L))))
    assert validate(full,L)==0
    # Equality at the first two vertices in the Erdos-Gallai inequalities.
    assert 2*(L+8) == 2+sum(min(2,d) for d in [6]*5+[3]*2+[1]*(2*L))
    p = endpoint(m,10*m)
    tv_lower = p-F(1,21)
    assert F(76,100)<p<F(77,100) and tv_lower>F(7,10)
    data = dict(n=n,m=m,L=L,realizations=str(21*comb(2*L,L)),
                source_sha256=PLAN['sha256'],python_torch=str(torch.__version__),
                script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                plan_sha256=hashlib.sha256((ROOT/'sparse_plan.json').read_bytes()).hexdigest(),
                success_rate_min=float(F(L*L+8,m*m)),success_rate_max=float(F(L*L+20,m*m)),
                mean_degree=2*m/n,endpoint=float(p),endpoint_floor_1e15=p.numerator*10**15//p.denominator,
                uniform=float(F(1,21)),tv_lower=float(tv_lower),
                small_rows=check_product(2,True),large_rows=check_product(L,False))
    print({k:v for k,v in data.items() if k!='realizations'},flush=True)
    draws = CONFIG['draws']
    rows = []
    core = sorted(CORES[0])
    for idx,method in enumerate(CONFIG['methods']):
        torch.manual_seed(CONFIG['seed']+idx)
        counts = [0]*21
        for _ in range(draws):
            if method=='pr':
                result = full.copy()
                swap(result,10*m,True,set(),n)
                i = validate(result,L)
            else:
                assert method in ('core_projection','residual_budget')
                result = core.copy()
                steps = retained(m,11,10*m) if method=='core_projection' else 110
                swap(result,steps,True,set(),9)
                assert len(result)==11
                i = CORE_IDS[frozenset(result)]
            counts[i] += 1
        theory = float(endpoint(11,110) if method=='residual_budget' else p)
        row = dict(method=method,draws=draws,counts=counts,observed=counts[0]/draws,
                   expected=theory,mc_se=(theory*(1-theory)/draws)**.5)
        print(row,flush=True)
        rows.append(row)
    data['draws'] = rows
    (ROOT/'sparse_results.json').write_text(json.dumps(data,indent=2)+'\n')


if __name__=='__main__':
    main()
