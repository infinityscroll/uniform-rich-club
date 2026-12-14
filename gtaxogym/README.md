# A degree-preservation check on GTaxoGym

On a four-cycle, a half-rewire in the released implementation can change the sorted degrees from **[2, 2, 2, 2]** to **[1, 2, 2, 3]**. In a replay on 1,000 IMDB-BINARY graphs with seed 0, 74 changed their degree multiset. These counts include loops and parallel edges exactly as emitted.

[Liu et al., LoG 2022, p. 4](https://proceedings.mlr.press/v198/liu22a/liu22a.pdf#page=4) describe RandRewire as a degree-preserving perturbation of half the edges. [Duggireddy, Appendix D](https://github.com/Third-Wheel/dependence-is-not-advantage/blob/e24470c6326a098d0106247ebcc2b292cde81c9d/site/dependence-is-not-advantage.pdf#page=12) later analyzes the released test scores under that interpretation. The [GTaxoGym graph job](https://github.com/G-Taxonomy-Workgroup/GTaxoGym/blob/c322d44c90321f3832db33441c87a92324cfc1b5/run/graph_tasks/run_small.sh#L42-L58) includes IMDB-BINARY. Its GCN test AUROCs are [0.68862 on the original graph](https://github.com/G-Taxonomy-Workgroup/GTaxoGym/blob/c322d44c90321f3832db33441c87a92324cfc1b5/agg_results/graph_gcn_results.json#L1833-L1843), [0.60250 after rewiring](https://github.com/G-Taxonomy-Workgroup/GTaxoGym/blob/c322d44c90321f3832db33441c87a92324cfc1b5/agg_results/graph_gcn_results.json#L10485-L10495) and [0.47344 without edges](https://github.com/G-Taxonomy-Workgroup/GTaxoGym/blob/c322d44c90321f3832db33441c87a92324cfc1b5/agg_results/graph_gcn_results.json#L4023-L4033).

**Interpretation.** Holding the degree distribution fixed is not guaranteed by this control. We did not reconstruct the original training environment, retrain the models, or estimate a change to the reported scores or rankings. Exact historical random draws remain unknown. This is a separate mechanism from finite-time mixing, and a separate implementation from the PyG proposal and graph-dependence.

## Why degrees change

The [configuration](https://github.com/G-Taxonomy-Workgroup/GTaxoGym/blob/c322d44c90321f3832db33441c87a92324cfc1b5/gtaxogym/config/perturbation_config.py#L67-L74) selects a ratio of 0.5 and sampling without replacement. The [transform](https://github.com/G-Taxonomy-Workgroup/GTaxoGym/blob/c322d44c90321f3832db33441c87a92324cfc1b5/gtaxogym/transform/perturbations/standard.py#L123-L149) marks both edges used after drawing both indices. Consequently the same still-unused index may be drawn twice. On a four-cycle there is just one iteration. With probability 1/4 both indices coincide and with conditional probability 1/2 the orientation is unchanged. In that branch the two assignments to one slot first store (a,a), then overwrite it with (b,b). This removes one degree from a and gives it to b. The chance of failure on this graph is exactly 1/8 under ideal independent draws.

The [witness](control.json) uses NumPy 2.3.3 seed 10, which produces indices 3 and 3 followed by orientation 0. The proof holds for any ordering of the input edges. A minimal guard after the second draw skips that attempted swap when the indices coincide. Otherwise every endpoint appears exactly as many times after the two assignments as before, even if two vertices coincide. The guard ensures degree preservation counting multiplicities. Skipping can reduce the number of rewired edges. Neither this guard nor the unmodified transform enforces a simple graph. A perturbation requiring distinct edges on every step should sample distinct available indices together.

## Try the correction

The [two-line patch](guard.patch) applies to the pinned GTaxoGym checkout. It skips an attempt when both sampled edge IDs agree. This preserves multiplicities while allowing fewer distinct swaps. The [upstream MIT notice](UPSTREAM-LICENSE) applies to the context lines. The change has only been tested locally.

~~~sh
git apply --check /path/to/guard.patch
git apply /path/to/guard.patch
~~~

## Replay

The [audit](audit.py) checks the pinned source SHA-256 before extracting only the RandomEdgeRewire class. The file has the same SHA-256 at [the November 2022 results commit](https://github.com/G-Taxonomy-Workgroup/GTaxoGym/commit/590bf495a99991d09f62b6eb8f0afec65cc70b94) and the pinned revision. A minimal unweighted input adapter supplies an edge index, configuration seed, and logging stub. Both edge orientations are stored. We verify [TU archive](https://chrsmrrs.github.io/datasets/docs/datasets/) digests and equal duplicate counts before collapsing repeated input edges. Each invocation creates its own RNG with the specified seed, matching the upstream routine. The [guarded comparison](control.py) modifies only the in-memory copy. Use Python with PyTorch and NumPy. The first replay used PyTorch 2.9.0 and NumPy 2.3.3. The saved records are from a second replay on PyTorch 2.9.1 and NumPy 2.2.6. All per-seed counts and affected graph identifiers matched across both runs. The scripts fetch the public sources and TU archives unless local files are supplied. Review the pinned code before executing it.

```sh
python3 -B audit.py
python3 -B control.py
```

| Dataset | Graphs | Sorted degrees changed at seeds 0, 1, 2, 3, 4 | Guarded |
|---|---:|---|---:|
| IMDB-BINARY | 1,000 | 74, 106, 109, 86, 169 | 0 each |
| IMDB-MULTI, supplemental test | 1,500 | 77, 86, 73, 80, 102 | 0 each |

In [12,500 graph and seed combinations](audit.json), 984 had at least one changed labeled degree and 962 had a different sorted degree sequence. With the guard both counts fell to zero. Graphs repeat across seeds and the transform resets the RNG per graph, so these are descriptive counts. Parallel edges and self-loops were measured separately. At seed 0 on IMDB-BINARY all 1,000 had a parallel nonloop edge and 857 had a loop.

The [Third-Wheel implementation](https://github.com/Third-Wheel/dependence-is-not-advantage/blob/e24470c6326a098d0106247ebcc2b292cde81c9d/src/graph_dependence/randomize.py#L57-L75) already rejects identical indices and other invalid proposals. It uses the same undirected proposal law as the [PyG PR](https://github.com/pyg-team/pytorch_geometric/pull/10947) for simple inputs without forbidden edges. The preprint's Appendix B uses ten attempts per edge on different node-level and link-prediction data. The movie-network diagnostic alone establishes no change to that paper's original experiments.

Codex developed this test and the experimental guard as part of Jitendra Prajapati’s project. Independent review and adoption remain open.
