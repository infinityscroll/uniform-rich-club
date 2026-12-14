# When a quarter of swap proposals succeed but the rich club barely changes

This follow-up to [the 21-state test](README.md) uses a connected graph with no universal vertices. The stock kernel in [PyG PR #10947](https://github.com/pyg-team/pytorch_geometric/pull/10947) correctly retains rejected proposals. Here the default budget can still exhaust itself on swaps unrelated to the requested statistic.

## A sparse example

Use two adjacent hubs. Connect both to all seven vertices of a five-clique plus a disjoint edge. Give each hub L distinct leaves. There are n = 9 + 2L vertices and m = 26 + 2L edges. The degrees, in decreasing order, are

```
L+8, L+8, 6, 6, 6, 6, 6, 3, 3, and 2L copies of 1.
```

The two hubs have total degree 2L+16, the maximum possible given everyone else's degrees. Attaining it requires the hubs to be adjacent, both to touch all seven core vertices, and every leaf to touch a hub. Exactly L leaves must belong to each hub. The remaining graph on the seven core vertices has the [21 realizations](README.md) described earlier. Each can occur with any choice of L out of the 2L leaves for the first hub.

A valid switch either exchanges two leaves on opposite hubs or changes two core edges. A mixed switch would break a forced adjacency or give a leaf a neighbor outside the hubs. In every state there are L² valid leaf exchanges and either 8 or 20 valid changes inside the core. The global acceptance probability therefore lies between (L²+8)/m² and (L²+20)/m², both tending to 1/4 as L increases.

Let H be the vertices with degree strictly greater than 3. H contains both hubs and the five high-degree core vertices. The induced graph on H is complete exactly when the initial core S is present. The core projection follows the same two-state recurrence as before, including the self-loops due to leaf moves. At t attempts its probability of S is

```
x_t = [1 + 20 (1−21/m²)^t] / 21.
```

Every realization of the core has the same number of extensions to a full graph. The uniform probability is 1/21. Thus the total variation distance for the **core marginal** equals x_t−1/21. For the full graph this gives a lower bound. At t=10m the probability of S tends to one as L increases, while the graph's mean degree tends to two.

## What the statistic sees at L = 353

This graph has 715 vertices, 732 edges and mean degree 2.048. Over 7,320 attempts the expected number of successful switches is between 1,702.41 and 1,702.59. Only 1.653 proposals on average pick two core edges, including invalid proposals. The calculated probability of a complete H is 0.762470131682408. Uniform sampling gives 0.047619047619048, and the total variation distance on the full graph is at least 0.714851084063360.

A single-threshold upper tail for the observed complete rich club therefore falls on opposite sides of 5% under these two laws. This is a constructed example with a fixed threshold, with no inference about real populations. The rich-club coefficient is 1 on S and 20/21 otherwise. Its reference mean is (20+x_t)/21, so the observed coefficient divided by that mean is 1.01144035 at the default endpoint versus 441/421 ≈ 1.04750594 under the uniform law. These are ratios to population means.

The [follow-up design](sparse_plan.json) used fresh seeds and 2,000 trials per arm. All full graph draws passed degree and structure checks. The last two arms return only the core statistic.

| Method | Complete H | Observed | Theory |
|---|---:|---:|---:|
| Original CPU routine on all 732 edges | 1,539 | 0.7695 | 0.762470 |
| Core projection preserving the finite endpoint law | 1,518 | 0.7590 | 0.762470 |
| 110 core attempts, changed endpoint law | 93 | 0.0465 | 0.047619 |

The pinned procedure, CPU setup and source verification are in [README.md](README.md). The smaller L=2 case checks the transition counts on all 126 graphs. At L=353, all pairings were enumerated for each of 21 different core states with a fixed leaf allocation. Permuting leaves covers all other allocations. [Raw counts](sparse_results.json) include all core states.

## Applying the test to other degree lists

A tight Erdős–Gallai inequality detects a decomposition from degrees alone. The underlying graph structure is classical. See [Barrus on equalities](https://arxiv.org/abs/1302.2703), [Barrus on realization graphs](https://arxiv.org/abs/1503.06073) and [Erdős, Miklós and Toroczkai on swap chains](https://arxiv.org/abs/1601.08224). The practical calculation below uses the edge-pair sampling probabilities of this particular PR.

Let C be the first k vertices in decreasing degree order, D the remaining vertices of degree at least k and A all others. A prefix is tight when

```
sum_{v in C} d(v) = k(k−1) + k |D| + sum_{v in A} d(v).
```

The right side adds up the maximum possible contributions to the left. Equality forces C to be complete, forces all C–D edges, and forces A to touch only C. The only edge sets that can change are C–A and D–D. A switch cannot move between these blocks. The two blocks have fixed individual degree lists at their respective endpoints, so their possible realizations form a Cartesian product. In particular the uniform D–D marginal is the uniform distribution on all simple realizations of the internal degrees d(v)−k.

For a strict degree threshold h ≥ k−1 all selected vertices are in C or D. Let x and y be their respective counts. The rich-club numerator, counted once per edge, is

```
x(x−1)/2 + xy + the selected internal edge count in D.
```

If D contains b internal edges, a trial picks both edges inside D with probability (b/m)². All other trials leave that block unchanged. For any t, the projected endpoint can be generated by a binomial number of ordinary D-only attempts with parameters t and (b/m)². For a uniform reference calculation one can instead use an exact counter or a separately justified uniform sampler on D. The 110-step result above applies to this particular core. The probability of selecting both edges is a diagnostic of the trial budget, with no general convergence guarantee.

[split.py](split.py) finds the cut minimizing b among all eligible tight prefixes in O(n log n) time from an existing simple graph's degree list. When it returns k=0 no smaller supported cut was found. It does not test graphicality. The diagnostic and its checks need only standard Python. The sparse benchmark needs PyTorch.

```sh
python3 -B split.py
python3 -B check_split.py
python3 -B sparse.py
```

[check_split.py](check_split.py) compares the exact one-step marginal and the high-degree edge formula with full enumeration on 5,305 graph–threshold pairs covering all labeled simple graphs with at least two edges through five vertices. Of those pairs, 270 have a smaller block with a nontrivial move. The [result](split_results.json) includes 21 further size-nine checks. The diagnostic assumes no forbidden pairs, loops, directed edges or connectivity constraints.
