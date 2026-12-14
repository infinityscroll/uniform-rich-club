# Finite-step effect on two public TU movie benchmarks

In IMDB-BINARY graphs 146, 270 and 398, the rich club above degree 6 is complete after 560 attempted swaps with probability **6.9736%** under the proposal law in [PyG PR #10947](https://github.com/pyg-team/pytorch_geometric/pull/10947). Its probability under the uniform reference law is **4.7619%**. The three rows repeat a single graph type. The original CPU loop produced the event on 1,046 of 15,000 fresh draws, or 6.9733%.

Another input, IMDB-MULTI graph 387, gives a larger absolute gap of 40.9471% versus 14.2857% at threshold 8. The finite endpoint effect holds on existing graph inputs as well as the [constructed examples](README.md).

## Design and computation

An earlier analysis of a different successful-swap law flagged seven rows in these same archives. This follow-up searched all 2,500 [TU movie graphs](https://chrsmrrs.github.io/datasets/docs/datasets/) for one tractable family. It is exploratory. The family consists of c universal vertices joined to the disjoint union of a clique of size a ≥ 3 and one additional edge. The statistic is completeness among vertices of degree strictly greater than c+1. We use the original one-based TU graph identifiers. The numbers do not test a movie classification claim or demonstrate adoption.

The [reader](movies.py) verifies both archive hashes, checks that each directed pair occurs twice and has a reverse, and collapses to simple undirected edges. The pinned [PyG TU reader](https://github.com/Raptorly1/pytorch_geometric/blob/5022205cc0fe677f78b55d76cbe636f3974afc9a/torch_geometric/io/tu.py#L76-L77) likewise coalesces edge indices. No labels or node attributes were used. Each matching row was reset between 5,000 draws using the unchanged CPU swap routine from the pinned source. The package wrapper was excluded.

The [21-state calculation](README.md) works for arbitrary a by replacing 21 with u = 1+a(a−1). There is one complete-club state and a(a−1) states having one missing clique edge. Independent exact enumeration checked that each alternative has a single return pairing to the complete state and that all moves stay in the catalogue. For a graph with m edges, the uniform complete-club probability is 1/u and the probability after 10m attempts is

```
[1+(u−1)(1−u/m²)^(10m)] / u.
```

## All matches

Of 2,500 rows, 27 matched the family and comprised 11 types. For the 2,473 other rows this calculation gives no answer. Exact rational comparisons showed three pointwise upper tails on opposite sides of 5%, all from the single type with c = a = 5. The threshold is illustrative. There is no claim of statistical significance across a scan. The 135,000 simulation draws were independent restarts, while the repeated graph types are not independent evidence about prevalence.

| c | a | m | Rows | Uniform | Default endpoint | Simulated |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 4 | 13 | 4 | 1/13 | 0.076951 | 0.072550 |
| 1 | 5 | 18 | 3 | 1/21 | 0.047625 | 0.048400 |
| 2 | 3 | 15 | 2 | 1/7 | 0.150341 | 0.150100 |
| 3 | 4 | 28 | 1 | 1/13 | 0.085473 | 0.081800 |
| 4 | 4 | 37 | 2 | 1/13 | 0.103966 | 0.103600 |
| 4 | 7 | 64 | 1 | 1/43 | 0.024395 | 0.025200 |
| 5 | 3 | 39 | 1 | 1/7 | 0.284682 | 0.292800 |
| 5 | 4 | 47 | 2 | 1/13 | 0.134527 | 0.139800 |
| 5 | 5 | 56 | 3 | 1/21 | 0.069736 | 0.069733 |
| 7 | 3 | 60 | 1 | 1/7 | 0.409471 | 0.418200 |
| 9 | 4 | 97 | 7 | 1/13 | 0.318353 | 0.320743 |

[Per-row counts and exact endpoint enclosures](movies_results.json) and the [follow-up protocol](movies_plan.json) accompany this table. Reproduce with `python3 -B movies.py`. It uses CPU PyTorch, the [pinned PR kernel](README.md), and the two public TU archives. If the local archives are absent, the script downloads the originals into memory and checks their SHA-256 digests before reading.

A replay on CPU PyTorch 2.9.1 after changing the optional local data directory reproduced the original 2.9.0 per-row counts and endpoint calculations. The stored JSON reflects the replay.

## Test the public PyG function

The [review example](https://github.com/pyg-team/pytorch_geometric/pull/10947#issuecomment-7691786270) uses a relabeling of IMDB-MULTI graph 387. Seven vertices are adjacent to all others. Five vertices remain, forming a triangle and an edge. Returning the edge between the two degree-eight vertices is equivalent to returning the original (unordered) edge set. The 12-vertex graph has 60 undirected edges.

[public_api.py](public_api.py) uses the actual PR checkout. In an environment with PyTorch and PyG dependencies, point PYTHONPATH at the [pinned revision](https://github.com/Raptorly1/pytorch_geometric/tree/5022205cc0fe677f78b55d76cbe636f3974afc9a). The script checks the hash of the imported augmentation module and needs no network access. Passing the optional original TU archive also checks the relabeling with PyG’s own reader.

~~~sh
PYTHONPATH=/path/to/pytorch_geometric python3 -B public_api.py /path/to/IMDB-MULTI.zip
~~~

With CPU PyTorch 2.9.1, the public function returned the starting edge set on 2,062 of 5,000 relabeled trials with seed 387. With the original labels and seed 1105287 it returned it on 2,091 of 5,000 trials, matching the earlier inner-loop count. The seeds and edge orders differ across those two runs.

A separate deterministic test in the same script supplies all 7,200 ordered pair and orientation choices to the original swap routine from each of the seven states. Exactly 12 choices move away from the initial state and two return to it from each alternative. All 50,400 transitions stay in the catalogue and the transition count matrix is symmetric. Integer comparisons at attempts 2,286 and 2,287 verify when this event first comes within one percentage point of its uniform probability.
