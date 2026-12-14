"""Validate the 12-vertex example on a checkout of PyG PR 10947.

Run python public_api.py for an offline check. A positional path to
IMDB-MULTI.zip also checks the original TU input using PyG's own reader.
"""
import hashlib
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from zipfile import ZipFile
import sys
import torch
from torch_geometric.io import read_tu_data
from torch_geometric.utils import degree_preserving_rewire
from torch_geometric.utils import augmentation as aug

UPSTREAM = '7d09230c65d0b8b0a3c29e7fdaa0f31a861f4759e763522025572e47fccaec69'
ARCHIVE = 'a4a302149ebf4c76fa1f0fb108baff89fcbf9d35de306b18f27a8419b9a1a690'
E = [(i, j) for i, j in combinations(range(12), 2)
     if i < 7 or j < 10 or i == 10]


def exhaustive():
    """Feed each possible pair and orientation to the PR's one-step kernel."""
    initial = frozenset(E)
    states = [initial]
    for i, j in combinations((7, 8, 9), 2):
        fixed = initial - {(10, 11), (i, j)}
        for a, b in ((i, j), (j, i)):
            states.append(fixed | {(a, 10), (b, 11)})
    assert len(set(states)) == 7
    choices = [(i, j, flip) for i in range(60) for j in range(60)
               for flip in (0, 1)]
    matrix = [[0] * 7 for _ in range(7)]
    # Mock only the two calls to torch.randint. Execute the original loop.
    class Numbers:
        def randint(self, high, size, device):
            assert device == 'cpu'
            assert (high, size) == ((60, (2, 1)) if self.first else (2, (1,)))
            return self
        def tolist(self):
            if self.first:
                self.first = False
                return [[self.i], [self.j]]
            return [self.flip]
    stream = Numbers()
    with patch.object(aug, 'torch', stream):
        for r, state in enumerate(states):
            base = sorted(state)
            for stream.i, stream.j, stream.flip in choices:
                stream.first = True
                edges = base.copy()
                aug._swap_edges(edges, 1, True, set(), 12)
                matrix[r][states.index(frozenset(edges))] += 1
    assert matrix[0] == [7188] + [2] * 6
    assert all(row[0] == 2 for row in matrix[1:])
    assert all(sum(row) == 7200 for row in matrix)
    assert list(map(list, zip(*matrix))) == matrix
    # Integer comparison for the first step with excess at most 0.01.
    def within(t):
        return 600 * pow(3593, t) <= 7 * pow(3600, t)
    assert not within(2286) and within(2287)
    print('Checked 50400 transitions. First step within 1 percentage point: 2287.')


def from_archive(archive):
    if hashlib.sha256(archive.read_bytes()).hexdigest() != ARCHIVE:
        raise ValueError('IMDB-MULTI.zip hash mismatch')
    with TemporaryDirectory() as tmp:
        with ZipFile(archive) as z:
            for name in ('A', 'graph_indicator', 'graph_labels'):
                dest = 'IMDB-MULTI_' + name + '.txt'
                (Path(tmp) / dest).write_bytes(z.read('IMDB-MULTI/' + dest))
        data, slices, _ = read_tu_data(tmp, 'IMDB-MULTI')
    a, b = slices['edge_index'][386:388].tolist()
    return data.edge_index[:, a:b]


def check_api(x, seed):
    deg = x[0].bincount().tolist()
    order = sorted(range(12), key=lambda i: -deg[i])
    assert [deg[i] for i in order] == [11]*7 + [9]*3 + [8]*2
    assert x.shape == (2, 120)
    actual = {(order.index(i), order.index(j)) for i, j in x.T.tolist()}
    assert actual == set(E) | {(j, i) for i, j in E}
    torch.manual_seed(seed)
    c = 0
    for _ in range(5000):
        y = degree_preserving_rewire(x, undirected=True)
        assert torch.equal(x[0].bincount(), y[0].bincount())
        c += bool(((y[0] == order[-2]) & (y[1] == order[-1])).any())
    print('PyTorch', torch.__version__, 'seed', seed, 'input recurred', c, 'of 5000')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions.')
    if hashlib.sha256(Path(aug.__file__).read_bytes()).hexdigest() != UPSTREAM:
        raise ValueError('Expected augmentation.py from PyG PR 10947 commit 5022205.')
    exhaustive()
    check_api(torch.tensor(E + [(j, i) for i, j in E]).t(), 387)
    if len(sys.argv) == 2:
        check_api(from_archive(Path(sys.argv[1])), 1094900 + 10000 + 387)
