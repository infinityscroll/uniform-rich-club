import urllib.request
from collections import Counter
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

import networkx as nx

hashes = {
    "IMDB-BINARY": "b291ec8b26d85c70faa2ba0a2433e1f407ed2ef5d0fc072d36b9a95e49a1bb27",
    "IMDB-MULTI": "a4a302149ebf4c76fa1f0fb108baff89fcbf9d35de306b18f27a8419b9a1a690",
}


def read(name):
    file = Path("work") / (name + ".zip")
    if not file.is_file():
        file.parent.mkdir(exist_ok=True, parents=True)
        data = urllib.request.urlopen(
            "https://www.chrsmrrs.com/graphkerneldatasets/" + name + ".zip", timeout=90
        ).read()
        assert sha256(data).hexdigest() == hashes[name]
        file.write_bytes(data)
    assert sha256(file.read_bytes()).hexdigest() == hashes[name]
    with ZipFile(file) as f:
        ind = [0] + list(
            map(int, f.read(name + "/" + name + "_graph_indicator.txt").splitlines())
        )
        G = [nx.Graph() for _ in range(max(ind) + 1)]
        assert max(ind) == {"IMDB-BINARY": 1000, "IMDB-MULTI": 1500}[name]
        for j, i in enumerate(ind[1:], 1):
            G[i].add_node(j)
        edges = Counter()
        for line in f.read(name + "/" + name + "_A.txt").splitlines():
            u, v = map(int, line.split(b","))
            assert u != v and ind[u] == ind[v]
            edges[u, v] += 1
            if u < v and edges[u, v] == 1:
                G[ind[u]].add_edge(u, v)
        assert all(edges[v, u] == 2 for u, v in edges)
    yield from enumerate(G[1:], 1)


def strip(G):
    while G:
        rm = [v for v, d in G.degree() if d == 0 or d == len(G) - 1]
        if not rm:
            break
        G = G.subgraph(set(G) - set(rm)).copy()
    return G


def seq(g):
    return tuple(sorted((d for v, d in g.degree()), reverse=True))


if __name__ == "__main__":
    for name in hashes:
        a = [seq(strip(G)) for _, G in read(name)]
        print(name, len(set(a)), Counter(map(len, a)).most_common(26))
        for n in [10, 11, 12, 13, 14, 15, 16, 18, 20, 24]:
            b = [t for t in a if 0 < len(t) <= n]
            print(n, len(b), len(set(b)), max(len(set(t)) for t in b))
        print(Counter(a).most_common(15))
