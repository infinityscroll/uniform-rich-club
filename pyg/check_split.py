"""Exhaustively verify the rich-club projection and its one-step law."""
from collections import Counter
from itertools import combinations, product
import json

from proof import ROOT, family, transitions
from split import projection


def check(g,n,t):
    d = Counter(a for edge in g for a in edge)
    cut = projection([d[i] for i in range(n)],t)
    inside = set(cut['vertices'])
    def induced(h):
        return frozenset((a,b) for a,b in h if a in inside and b in inside)
    def club_edges(h):
        return sum(1 for a,b in h if d[a]>t and d[b]>t)
    u = induced(g)
    assert len(u)==cut['b']
    expected = transitions(u)
    expected[u] += len(g)**2-len(u)**2
    actual = Counter()
    for h,weight in transitions(g).items():
        v = induced(h)
        assert club_edges(h)==cut['fixed_high_edges']+club_edges(v)
        actual[v] += weight
    assert expected==actual
    return 0<len(u)<len(g) and len(actual)>1


if __name__=='__main__':
    count = active = graphs = 0
    for n in range(2,6):
        pairs = list(combinations(range(n),2))
        for bits in product([False,True],repeat=len(pairs)):
            g = frozenset(e for e,keep in zip(pairs,bits) if keep)
            if len(g)<2:continue
            graphs += 1
            for t in range(n):
                active += check(g,n,t)
                count += 1
    for g in family(2):
        assert check(g,9,3)
    L = 353
    cut = projection([L+8]*2+[6]*5+[3]*2+[1]*(2*L),3)
    assert cut['m']==732 and cut['k']==2 and cut['b']==11
    assert cut['vertices']==list(range(2,9)) and cut['fixed_high_edges']==11
    report = dict(graphs=graphs,graph_threshold_pairs=count,
                  smaller_projection_with_a_valid_move=active,extra_9_node_checks=21)
    print(report)
    (ROOT/'split_results.json').write_text(json.dumps(report,indent=2)+'\n')
