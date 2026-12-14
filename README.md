# Rich-club normalization when swaps stall

[**Try the swap calculator**](https://infinityscroll.github.io/uniform-rich-club/) · [See the 27 movie cases](pyg/MOVIES.md) · [Check the sparse example](pyg/SPARSE.md)

A Python and C++ research prototype for simple undirected NetworkX graphs. The main question is whether high-degree vertices are unusually interconnected. The comparison population gives equal weight to every labeled graph with the observed degree at each vertex. Connectivity is unrestricted. Edge attributes are ignored.

**An unmodified NetworkX 3.7 run reached its swap limit on 1,308 of 2,500 movie graphs. The new function returned a finite curve on all 2,500.** Most of the failed inputs were simple. For 974 the degree information alone fixed every measured score. Of the remaining 334, the default implementation used direct counts for 211 and the sampler for 123. Those 334 rows span 146 different residual degree lists. No one has established that these benchmarks reflect the prevalence of the problem in production.

[Source of the 2,500 inputs](https://chrsmrrs.github.io/datasets/docs/datasets/) · [Full run](trial.jsonl) · [Accuracy](accuracy.json) · [Algorithms and proofs](method.md) · [Local design](DESIGN.md)

## How far can a short run be from uniform?

The [new PyG study](pyg/README.md) checks a different walk that counts attempted swaps. We tested the unmodified swap loop proposed in [PyG PR #10947](https://github.com/pyg-team/pytorch_geometric/pull/10947). It already warns that finite samples need not be uniform. On [IMDB-MULTI graph 387](pyg/MOVIES.md), the chance of a complete high-degree group after 600 attempts is **40.95%**. Uniform sampling gives **14.29%**. The exact calculation applies to 27 of the 2,500 benchmark rows. We also give a [connected sparse example](pyg/SPARSE.md), a [degree-only diagnostic](pyg/split.py) and a way to skip ineffective attempts while preserving the finite distribution.

## Does the rewiring preserve the degrees?

A [separate GTaxoGym benchmark check](gtaxogym/README.md) found that the published transform can select the same edge twice in one attempt. The four-cycle witness changes sorted degrees from 2, 2, 2, 2 to 1, 2, 2, 3. Across 12,500 movie graph and seed combinations, 984 changed at least one vertex degree. A [small guard](gtaxogym/guard.patch) reduced this to zero when counting edge multiplicities. The effect on published training results is unknown. This issue concerns a different implementation from PyG.

## A seven-vertex test with no dependencies

Run `python3 seven.py` with no dependencies. Five actors form a clique and two others share one edge. There are exactly 21 labeled graphs with those degrees. Only the observed graph has all ten possible links among the five high-degree actors, giving a uniform upper tail of **1/21**. It also has 20 possible successful switches, while every other realization has eight. A walk that counts only successful switches therefore assigns that graph **20/(20 + 20 × 8) = 1/9** of its stationary mass. The [standalone calculation](seven.py) enumerates the states and counts their neighbors.

This example separates two reference distributions. The finite NetworkX function reports ratios and can run out of attempts before returning a value. The larger-graph sampler below uses a recent mathematical bound to choose the work per retained graph. The seven-vertex calculation needs only counting.

## Use on a graph

Use Python 3.12 with NetworkX 3.7 and a 64-bit C++17 compiler with unsigned 128-bit arithmetic. Build in an extracted copy. Commands assume macOS or Linux.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
sh build.sh
python3 - <<'PY'
import networkx as nx
from normalize import rich_club_coefficient
from audit import audit
from endtest import endpoint_test

g = nx.disjoint_union(nx.complete_graph(5), nx.complete_graph(2))
print(rich_club_coefficient(g, seed=29))
print(audit(g)[0]['uniform']['tail'])  # 1/21
print(endpoint_test(g, N=5000, seed=29)['curve'][1])
PY
~~~

Use the local import in place of a call to the [NetworkX coefficient](https://networkx.org/documentation/stable/reference/algorithms/generated/networkx.algorithms.richclub.rich_club_coefficient.html) when the intended reference is uniform. Both produce a dictionary keyed by degree threshold. The new API accepts normalized and seed. It uses target and mode instead of Q or n_samples. Zero denominators return None. NetworkX's successful-swap model has different semantics. This is a separate implementation and is unaffiliated with NetworkX.

* **auto** removes forced edges, uses exact rational means for up to 12 remaining vertices and a sampled mean for larger eligible inputs. All curves are restored to original thresholds. A constant score is handled without a simulation.
* **exact** allows up to 17 remaining vertices for nontrivial splits. Runtime and memory can increase sharply. **sample** forces a serial simulation for eligible splits. The default 0.02 target is an individual upper-rank RMS under the null. The normalized ratio has its own conservative [fixed-input error bound](accuracy.py). That bound can be large.
* **audit** gives the exact uniform and uncapped successful-swap histograms on the smaller problems. **endpoint_test** gives both a raw tail estimate and a corrected p-value with a pointwise simulation RMS bound on each fixed input. The [fixed-input derivation](endpoint.md) separates precision from validity of the test under the model. Never interpret a realized zero simulated exceedance count as proof of impossibility.
* **clubtest.calibrated_test** supplies a single scan p-value over thresholds. It includes the observed graph at a uniform position in a reversible path. [Serial test and accuracy](math.md) explains ties, selection and why this is a different guarantee. A [comparison with earlier dependence bounds](comparison.md) concerns theoretical guarantees only.

### Where the recent math enters

[OpenAI result 131](https://github.com/openai/math/blob/main/lean/docs/131.md) and [Short's sharper bound](https://github.com/sevenevesai/SharpSwitchGap) determine how far apart to take retained graphs, how many trades to use, and how to quantify the statistical error. The original paper's [Corollary 7.3](https://github.com/openai/math/blob/main/preprints/Polynomial-Mixing-of-the-Switch-Chain-for-Every-Graphical-Degree-Sequence-September-25-2026/main.pdf#page=16) suffices at twice the default stride. The separate exact method and forced-edge shortcuts work without the mixing results. The serial rank test and Curveball trades have prior literature. The contributions proposed here include a way to calculate both exact laws together and bounds for estimating and testing tails. Jitendra Prajapati initiated the investigation into practical uses of recent mathematical results. Codex developed the algorithms, proofs, code and tests in this release. These are research prototypes. Originality, independent review and adoption remain open.

## What happened on the data

The [dataset reader](dataset.py) verifies SHA-256 digests for both TU archives and checks repeated opposite orientations before treating each pair as a single edge. No genre data are used. Repeated networks are retained. These are experiments on existing inputs and do not challenge findings in a movie classification study.

| Collection | Inputs | NetworkX returned | Attempt limit | New function returned |
|---|---:|---:|---:|---:|
| IMDB-BINARY | 1,000 | 698 | 302 | 1,000 |
| IMDB-MULTI | 1,500 | 494 | 1,006 | 1,500 |

The [trial](trial.py) calls the stock function once per graph using Q=100 and one sample. The same integer seed is supplied to each implementation. They use different random generators, reference laws and amounts of work. This measures completion under those defaults. It does not compare equal-time estimators. The [degree-only calculation](deployment.json) rules out completion on 939 inputs and gives a theoretical chance below 10⁻¹² on another 87. Every one of these 1,026 calls hit the attempt limit. Other outcomes can depend on seed.

Of the 123 sampler cases where the stock call failed, 52 were still small enough for a separate exact check at a higher limit. Across their 88 eligible thresholds, the normalized ratio had RMS error 0.0006105 and maximum absolute error 0.001958 rounded up. On the other 71 graphs, [a second run](repeat.json) used fresh seeds, the original OpenAI stride and a 0.01 rank target. The normalized ratios at 197 thresholds differed by 0.0003594 RMS, at most 0.001434. This checks repeatability, with no exact answer for these 71. Across *all* 686 sampled thresholds with exact answers the RMS error was 0.002053 and the worst error was 0.018211. [Per-threshold results](accuracy.jsonl) include successes and failures of the stock call.

### Comparing the null distributions

The [initial design](DESIGN.md) specified a degree-only primary split and an exploratory scan. The software trial and larger reruns were follow-ups. Of the 2,500 rows, 1,077 lacked an eligible split, 904 entered the exact comparison and 519 had too many remaining vertices for the counter. The [535 tables](work/census.txt) represent 275 residual degree lists. Their largest population contains 48,696,496,776,332,877,735,874,645,875 labeled graphs. The [serial scan](scans.jsonl) covered all eligible sizes. Against the 1,269 exact threshold comparisons the sampled upper rank had empirical RMS error 0.00356145.

In [seven rows](summary.json) the exact uniform upper tail and stationary upper tail of an uncapped walk that counts only successful swaps fall on opposite sides of 5%. All were primary splits. Six rows share a five-clique and a separate edge after stripping fixed vertices, giving 1/21 versus 1/9. One has a seven-clique and a separate edge, giving 1/43 versus 1/13. Two shapes explain the entire finding. These are pointwise illustrations without a claim of statistical discovery across 2,500 tests. NetworkX itself reports ratios. In [separate follow-ups](targets.json) its default ran out of attempts on all seven. The corrected one-ended simulations used 100,000 retained states each and fell below 5% in those particular runs.

## Reproduce and inspect

* Run **node check_demo.cjs** with Node.js 18+ to check the interactive calculator against the stored counts and probabilities for all 31 curves.

* Run **sh replay.sh** after installing the dependency for an offline build, integrity check, exact small-graph tests, trajectory checks and recalculation of the headline counts from included results.
* Run **sh replay.sh exact** to recompute every exact histogram. On this Apple Silicon host a separate fresh compile and rerun took about 76 seconds for the counting step with 682 MB peak resident memory and matched the saved histogram file byte for byte. Two exploratory slower builds were stopped before completion. Improving the residual-degree ordering reduced repeated work.
* Run **sh replay.sh full** to also fetch the two public archives, run both implementations from scratch, redo all scores and compare the records. Set JOBS to change the four-worker pool. The source archives are omitted. A local copy with the expected filename under work will be reused. Fresh outputs go to a temporary directory. The recorded environment was Python 3.12.9 on macOS Arm64. Seeds may depend on the Python and NetworkX versions.

[Atlas checks](checks.json) compared 241 histogram tables against direct move counts on 768 eligible isomorphism types. All 194 movie tables with at most 13 remaining vertices also agreed under complementation and with a separate Python recurrence for uniform counts. The normalization API matched exact ratios on all 1,245 nonempty-edge Atlas graphs. The trajectory tests cover small exact Markov models. They cannot establish correctness on every input or priority of the proposed results.
