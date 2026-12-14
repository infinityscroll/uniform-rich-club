"""Exact cross-checks between the pinned routine and the independent enumerator."""
from collections import Counter
from itertools import combinations, product
import json

from measure import load_swap, partition
from proof import ROOT, family, transitions


class Fixed:
    """Supply both randint results for one explicitly chosen proposal."""
    def set_draw(self, i, j, flip, m):
        self.calls = [((m, (2, 1)), [[i], [j]]), ((2, (1,)), [flip])]

    def randint(self, *args, device):
        assert device == 'cpu'
        expected, self.values = self.calls.pop(0)
        assert args == expected
        return self

    def tolist(self):
        return self.values


def check_draws():
    fixed = Fixed()
    swap = load_swap(fixed)
    checked = 0
    for g in family(0):
        edges = sorted(g)
        m = len(edges)
        counts = Counter()
        for i,j,flip in product(range(m),range(m),range(2)):
            fixed.set_draw(i,j,flip,m)
            working = edges.copy()
            swap(working, 1, True, set(), 7)
            assert not fixed.calls
            counts[frozenset(working)] += 1
            checked += 1
        assert counts==Counter({h:2*mass for h,mass in transitions(g).items()})
    return checked


def check_partition():
    checked, nontrivial = 0, 0
    for n in range(2,6):
        possible = list(combinations(range(n),2))
        for bits in product([False,True], repeat=len(possible)):
            full = frozenset(e for e,keep in zip(possible,bits) if keep)
            m = len(full)
            if m<2:
                continue
            sub, forced = partition(sorted(full), n)
            sub, forced = frozenset(sub), frozenset(forced)
            r = len(sub)
            assert sub|forced == full and not sub&forced
            expected = transitions(full)
            got = Counter({h|forced:z for h,z in transitions(sub).items()})
            got[full] += m*m-r*r
            assert got==expected
            checked += 1
            if forced and len(expected)>1:
                nontrivial += 1
    return checked, nontrivial


if __name__ == '__main__':
    checked, nontrivial = check_partition()
    data = dict(pinned_proposals_checked=check_draws(),graphs_checked=checked,
                graphs_with_universal_and_a_valid_switch=nontrivial)
    print(data)
    (ROOT/'verification.json').write_text(json.dumps(data,indent=2)+'\n')
