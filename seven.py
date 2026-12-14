"""Reproduce the seven-vertex example by enumeration with the Python standard library."""
from collections import Counter
from fractions import Fraction
from itertools import combinations


def graph_states():
    degrees = [4, 4, 4, 4, 4, 1, 1]
    possible = list(combinations(range(7), 2))
    for edges in combinations(possible, sum(degrees) // 2):
        deg = [0] * len(degrees)
        for a, b in edges:
            deg[a] += 1
            deg[b] += 1
        if deg == degrees:
            yield frozenset(edges)


def main():
    states = list(graph_states())
    # Two graphs of the same degrees differing by exactly two deleted and
    # two inserted edges are adjacent by one legal switch.
    hist = Counter()
    for g in states:
        neighbors = sum(len(g - h) == 2 for h in states)
        internal = sum(b < 5 for a, b in g)
        hist[internal, neighbors] += 1
    assert hist == {(10, 20): 1, (9, 8): 20}
    w = sum(degree * count for (_, degree), count in hist.items())
    p = Fraction(sum(count for (edges, _), count in hist.items() if edges == 10), len(states))
    q = Fraction(sum(degree * count for (edges, degree), count in hist.items() if edges == 10), w)
    assert p == Fraction(1, 21) and q == Fraction(1, 9)
    print("Uniform over labeled graphs:", p)
    print("Stationary law after successful switches:", q)


if __name__ == "__main__":
    main()
