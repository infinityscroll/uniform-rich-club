"""Find degree-sum equalities that isolate a rich-club statistic.

Input must be the nonnegative integer degrees of an existing undirected
simple graph in vertex order. This is a diagnostic, not a graphicality test.
"""
from bisect import bisect_right
from itertools import accumulate
from fractions import Fraction
from math import comb


def projection(degrees, threshold):
    """Return the smallest internal block exposed by a tight prefix.

    All eligible cuts exclude their variable low tail from the rich club.
    Ties in degree use original index. No graph traversal is required.
    """
    degrees = list(degrees)
    n = len(degrees)
    if not isinstance(threshold, int) or threshold < 0:
        raise ValueError('threshold must be a nonnegative integer')
    if any(type(v) is not int or not 0 <= v < n for v in degrees):
        raise ValueError('each degree must be in [0,n)')
    order = sorted(range(n), key=lambda v: -degrees[v])
    neg = [-degrees[v] for v in order]
    sums = [0]+list(accumulate(-d for d in neg))
    if sums[-1]%2:
        raise ValueError('odd degree sum')
    m = sums[-1]//2
    high = bisect_right(neg,-threshold-1)
    # k=0 is the identity cut. b measures the remaining D-D edges.
    chosen = (m,0,n)
    for k in range(1,min(n,threshold+1)+1):
        end = bisect_right(neg,-k,lo=k)
        cap = k*(k-1) + k*(end-k) + sums[n]-sums[end]
        if sums[k] != cap:
            continue
        twice_b = sums[end]-sums[k]-k*(end-k)
        assert twice_b>=0 and twice_b%2==0
        chosen = min(chosen,(twice_b//2,k,end))
    b,k,end = chosen
    selected_prefix = min(high,k)
    selected_inner = high-selected_prefix
    assert high<=end
    fixed = comb(selected_prefix,2)+selected_prefix*selected_inner
    return dict(k=k,vertices=order[k:end],m=m,b=b,
                high=high,high_inner=selected_inner,fixed_high_edges=fixed,
                trial_probability=Fraction(b*b,m*m) if m else Fraction(0))


if __name__=='__main__':
    L = 353
    result = projection([L+8]*2+[6]*5+[3]*2+[1]*(2*L),3)
    print(result)
    print('Expected internal trials at default budget',float(10*result['m']*result['trial_probability']))
