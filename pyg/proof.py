"""Exact switch-state and endpoint checks. Python standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
import json,math
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def family(c):
    # Identify all graphs having the labeled degrees. Universal edges are forced.
    heavy=range(c,c+5);l=c+5;r=c+6
    forced={(a,b) for a in range(c) for b in range(a+1,c+7)}
    clique=set(combinations(heavy,2))
    original=frozenset(forced|clique|{(l,r)})
    states=[original]
    for u in heavy:
        for v in heavy:
            if u!=v:
                states.append(frozenset(forced|clique.difference({tuple(sorted((u,v)))})|{(u,l),(v,r)}))
    assert len(set(states))==21
    return states

def transitions(edges):
    # Enumerate all unordered edge pairs and both alternative perfect matchings.
    # Rejection and sampling an edge twice are added to the diagonal separately.
    counts=Counter()
    for (a,b),(u,v) in combinations(edges,2):
        if a==u or b==u or a==v or b==v:continue
        for c,d in ((u,v),(v,u)):
            x=(c,a) if c<a else (a,c)
            if x in edges:continue
            y=(d,b) if d<b else (b,d)
            if y in edges:continue
            g=(edges-{(a,b),(u,v)})|{x,y}
            counts[g]+=1
    m=len(edges)
    counts[edges]=m*m-sum(counts.values())
    return counts

def transition_table(c):
    graphs=family(c)
    m=len(graphs[0])
    assert m==c*(c-1)//2+7*c+11
    table=[]
    for i,g in enumerate(graphs):
        d=Counter(v for edge in g for v in edge)
        assert [d[j] for j in range(c+7)]==[c+6]*c+[c+4]*5+[c+1]*2
        row=transitions(g)
        assert set(row)<=set(graphs) and sum(row.values())==m*m
        nums=[row[h] for h in graphs]
        assert nums[0]==(m*m-20 if i==0 else 1)
        assert nums[i]==m*m-(20 if i==0 else 8)
        table.append(nums)
    assert table==[list(r) for r in zip(*table)]
    return m,table

def endpoint(m,t):
    # Numeric implementation of an exact rational polynomial, kept as a numerator and denominator.
    d=(m*m)**t
    return F(d+20*(m*m-21)**t,21*d)

def main():
    base,ref=transition_table(0); assert base==11
    rows=[]
    for c in [0,8,32]:
        m,t=(base,ref) if not c else transition_table(c)
        assert all(t[i][j]==ref[i][j]+(m*m-121)*(i==j) for i in range(21) for j in range(21))
        # Two-state lumping. Verify the closed form by the exact recurrence for short times.
        x=F(1)
        for n in range(150):
            assert x==endpoint(m,n)
            x=(1-F(20,m*m))*x+F(1,m*m)*(1-x)
        prob=endpoint(m,10*m)
        gap=prob-F(1,21)
        if c==32:assert prob>F(76,100) and gap>F(7,10)
        if c==0:assert 0<gap<F(1,10**9)
        # Directed enclosures of the endpoint, without converting the full giant integer to text.
        scale=10**15
        lo=(prob.numerator*scale)//prob.denominator
        assert F(lo,scale)<=prob<F(lo+1,scale)
        # Minimum number of trials needed for 1% TV on this specific initial graph.
        steps=math.ceil(math.log(.01*21/20)/math.log1p(-21/(m*m)))
        assert endpoint(m,steps)-F(1,21)<=F(1,100)<endpoint(m,steps-1)-F(1,21)
        rows.append(dict(c=c,n=c+7,m=m,states=21,attempts=10*m,transition_den=m*m,
                         transition_nums=t,endpoint_numerator_floor=lo,scale=scale,
                         endpoint_probability=float(prob),tv=float(gap),first_trial_at_tv_1pct=steps))
        print(c,m,float(prob),float(gap),steps,flush=True)
    (ROOT/'certificate.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':main()
