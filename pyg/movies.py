"""Verify all public TU movie rows of the form K_c joined to K_a + K_2."""
from collections import Counter
from fractions import Fraction as F
import hashlib
from io import BytesIO
import json
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

from proof import ROOT, transitions
from split import projection

CONFIG = json.loads((ROOT/'movies_plan.json').read_text())


def graphs(dataset):
    local = ROOT.parent / 'work' / (dataset+'.zip')
    if local.is_file():
        data = local.read_bytes()
    else:
        url = 'https://www.chrsmrrs.com/graphkerneldatasets/'+dataset+'.zip'
        with urlopen(url, timeout=90) as stream:
            data = stream.read()
    if hashlib.sha256(data).hexdigest() != CONFIG['archives'][dataset]:
        raise ValueError('Archive digest mismatch')
    with ZipFile(BytesIO(data)) as f:
        prefix = dataset+'/'+dataset
        ids = [0]+list(map(int,f.read(prefix+'_graph_indicator.txt').splitlines()))
        mapping = [0]*len(ids)
        sizes = Counter()
        for i,g in enumerate(ids[1:],1):
            mapping[i] = sizes[g]
            sizes[g] += 1
        groups = [set() for _ in range(max(ids)+1)]
        counts = Counter()
        for row in f.read(prefix+'_A.txt').splitlines():
            a,b = map(int,row.split(b','))
            assert ids[a]==ids[b] and a!=b
            counts[a,b] += 1
            if a<b:
                groups[ids[a]].add((mapping[a],mapping[b]))
        assert all(v==counts[b,a]==2 for (a,b),v in counts.items())
    for i,g in enumerate(groups[1:],1):
        yield i,sizes[i],frozenset(g)


def classify(n,g):
    degree = Counter(v for e in g for v in e)
    c = sum(degree[i]==n-1 for i in range(n))
    a = n-c-2
    if a<3:return
    if sorted(degree.values()) != [c+1]*2+[c+a-1]*a+[n-1]*c:return
    low = tuple(i for i in range(n) if degree[i]==c+1)
    if low not in g:return
    cut = projection([degree[i] for i in range(n)],c+1)
    assert cut['b']==a*(a-1)//2+1 and cut['k']==c
    return c,a,low


def verify_lumping(g,n,c,a,low):
    m = len(g)
    u = 1+a*(a-1)
    adjacent = transitions(g)
    assert len(adjacent)==u and adjacent[g]==m*m-u+1
    for h,weight in adjacent.items():
        if h==g:continue
        assert low not in h and weight==1
        next_ = transitions(h)
        assert next_[g]==1 and set(next_)<=set(adjacent)
    k = m*m
    t = 10*m
    prob = F(k**t+(u-1)*(k-u)**t,u*k**t)
    return F(1,u),prob


def main():
    from measure import PLAN, load_swap, torch
    torch.set_num_threads(1)
    swap = load_swap()
    results = []
    totals = Counter()
    N = CONFIG['draws']
    for z,dataset in enumerate(CONFIG['archives']):
        for i,n,g in graphs(dataset):
            totals[dataset] += 1
            params = classify(n,g)
            if not params:continue
            c,a,low = params
            uniform,p = verify_lumping(g,n,c,a,low)
            initial = sorted(g)
            seen = 0
            torch.manual_seed(CONFIG['seed']+10000*z+i)
            catalogue = transitions(g)
            for _ in range(N):
                tmp = initial.copy()
                swap(tmp,10*len(g),True,set(),n)
                assert frozenset(tmp) in catalogue
                seen += low in tmp
            row = dict(dataset=dataset,id=i,n=n,m=len(g),c=c,a=a,threshold=c+1,
                       uniform=str(uniform),endpoint=float(p),
                       endpoint_floor_1e15=p.numerator*10**15//p.denominator,
                       crossing=uniform<=F(1,20)<p,draws=N,count=seen,observed=seen/N)
            print(row,flush=True)
            results.append(row)
    assert totals=={'IMDB-BINARY':1000,'IMDB-MULTI':1500}
    data = dict(source_sha256=PLAN['sha256'],torch=str(torch.__version__),
                script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                plan_sha256=hashlib.sha256((ROOT/'movies_plan.json').read_bytes()).hexdigest(),
                rows=totals,match=len(results),crossings=sum(r['crossing'] for r in results),results=results)
    (ROOT/'movies_results.json').write_text(json.dumps(data,indent=2)+'\n')


if __name__=='__main__':
    main()
