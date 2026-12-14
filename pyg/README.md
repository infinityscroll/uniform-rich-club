# A 21-state mixing test for PyG degree-preserving rewiring

[PyG PR #10947](https://github.com/pyg-team/pytorch_geometric/pull/10947) proposes a default of ten attempted swaps per non-loop edge. Its [pinned source](https://github.com/Raptorly1/pytorch_geometric/blob/5022205cc0fe677f78b55d76cbe636f3974afc9a/torch_geometric/utils/augmentation.py#L250-L401) explicitly warns that finite runs need not be uniform. This example quantifies the size of the effect and suggests two possible improvements for simple undirected graphs with universal vertices. Neither prototype has been adopted upstream.

**At 39 vertices, the initial graph occurs with probability 76.22% after the default 7,310 steps. A uniform draw gives it probability 4.76%.** Adding more universal vertices drives the default endpoint probability toward one without changing the number of realizations.

A [follow-up on two TU datasets](MOVIES.md) found 27 matching graphs among 2,500. On IMDB-MULTI graph 387 the exact endpoint probability is **40.95%** against **14.29%** under uniform sampling. The [sparse construction](SPARSE.md) shows why even a substantial rate of successful swaps can be misleading.

Jitendra Prajapati initiated the project. Codex developed this analysis, code and experiments. Independent review is welcome.

## A polynomial for the exact endpoint

Start with a five-vertex clique and a disjoint edge. Add `c` new vertices, joining each of them to every other vertex. Call this initial state S. The number of edges is

```
m = c(c−1)/2 + 7c + 11.
```

The universal vertices have degree `c+6`, so every incident edge is forced. On the remaining vertices, the five high degrees are 4 and the two low degrees are 1. If the low vertices attach to one another, all other residual edges are forced, yielding S. Otherwise each low vertex attaches to a different high vertex and the high clique is missing the edge between those two vertices. Attaching both to the same high vertex would require deleting an edge with both endpoints there. There are exactly 5 × 4 = 20 ordered choices, so the realization space contains 21 labeled graphs. S is also exactly the event that the rich club of vertices with degree strictly greater than `c+1` is complete.

Each valid alternative pairing of two edges occurs with probability `1/m²`, accounting for both orders and one of two orientations. From S, 20 alternatives lead to the other states. Each other state has exactly one alternative returning to S. Define `x_t` as the probability of S at time `t`, starting from S. Then

```
x_0     = 1
x_{t+1} = (1−20/m²) x_t + (1−x_t)/m²
x_t     = [1 + 20 (1−21/m²)^t] / 21.
```

By permutation symmetry of the five high vertices the other 20 states are equiprobable. The absolute excess `x_t−1/21` therefore equals the full total variation distance to the uniform distribution. Equivalently, the two-state transition matrix has characteristic polynomial `(z−1)(z−1+21/m²)`. At `t=10m`, Bernoulli's inequality gives `x_t ≥ 1−200/m`.

| Universal vertices | Edges | Default attempts | Exact endpoint rate, rounded | TV distance | First step at TV ≤ 1% from S |
|---:|---:|---:|---:|---:|---:|
| 0 | 11 | 110 | 0.047619048365 | 7.455 × 10⁻¹⁰ | 24 |
| 8 | 95 | 950 | 0.151772258756 | 0.104153211137 | 1,956 |
| 32 | 731 | 7,310 | 0.762189622708 | 0.714570575089 | 115,939 |

`proof.py` exhaustively constructs all three transition matrices. It verifies the polynomial against rational recurrence values at steps 0–149, evaluates the default endpoint with integers, and checks the two exact adjacent rational values bracketing each 1% crossing. In `certificate.json` the transition numerators use the shared row denominator `transition_den`. The probability belongs to `[endpoint_numerator_floor, endpoint_numerator_floor+1) / scale`. The step thresholds refer to this initialization, with no worst-case mixing assertion.

## Two changes with different semantics

Any selected edge incident to a universal vertex makes a nontrivial swap impossible. Reconnecting that vertex either duplicates an existing edge, creates a loop or reuses an unchanged edge. Degrees remain fixed, so these forced edges are the same at every step. Let `r` be the number of edges with neither endpoint universal. Deleting the universal vertices gives a bijection of the realization spaces. For the ideal independent uniform draws in the PR kernel the one-step law is

```
K_m = [1−(r/m)²] I + (r/m)² K_r.
```

**Preserve the finite law.** Draw `L ~ Binomial(t, (r/m)²)` and perform L attempts on the remaining graph. Restore the forced edges. The binomial expansion gives exactly `K_m^t` for the unordered graph. The prototype counts two independent integer ranks below r at each step in bounded chunks, avoiding floating-point binomial parameters. It still does O(t) work for the random ranks. This changes the random stream and can return a different graph under a fixed seed. It leaves the default distribution's mixing error unchanged.

**Change the finite law explicitly.** Run `10r` attempts on the remaining graph and restore the forced edges. Here r is always 11, giving the first row's probability and TV distance for all three graphs. This choice preserves uniform stationarity and changes the interpretation of the default budget. There is no general mixing guarantee at `10r`. Both prototypes return the input when fewer than two active edges remain. Their scope here excludes directed edges, loops, and forbidden pairs.

## Measurements

`measure.py` checks the SHA-256 in `plan.json` and extracts only the unmodified `_swap_edges` function using Python's AST. Each draw starts from a fresh sorted simple edge list for S. The PyG wrapper and input tensor conversions were excluded in all arms. The timer covers reduction, random draws, the swap loop and restoration. Five warmups preceded ten blocks of 200 draws per arm, with rotating order. Each block has a distinct seed. Every one of 18,000 timed outputs was checked against the entire 21-state catalogue.

| c | Kernel | S out of 2,000 | Observed | Theory | Median block mean, µs per draw |
|---:|---|---:|---:|---:|---:|
| 0 | PR | 96 | 0.0480 | 0.047619 | 25.59 |
| 0 | Same law | 96 | 0.0480 | 0.047619 | 26.34 |
| 0 | Residual budget | 111 | 0.0555 | 0.047619 | 26.31 |
| 8 | PR | 263 | 0.1315 | 0.151772 | 184.69 |
| 8 | Same law | 304 | 0.1520 | 0.151772 | 29.54 |
| 8 | Residual budget | 100 | 0.0500 | 0.047619 | 34.13 |
| 32 | PR | 1,496 | 0.7480 | 0.762190 | 1,928.38 |
| 32 | Same law | 1,526 | 0.7630 | 0.762190 | 125.75 |
| 32 | Residual budget | 79 | 0.0395 | 0.047619 | 80.57 |

The largest discrepancy is the PR arm at c=8, about 2.53 binomial standard errors below theory. The proof and exhaustive checks stand independently of Monte Carlo. At c=32 the same-law kernel ran about 15.3 times as fast in this local test. At c=0 both modifications added overhead. These timings are specific to three constructed inputs, macOS arm64, Python 3.14.6 and PyTorch 2.9.0 with one CPU thread. `draws.json` includes all block times, state counts, standard errors and hashes. No end-to-end package or application performance was measured.

## Reproduce

Run from this directory with assertions enabled. The first command only needs Python's standard library. The remaining commands need CPU PyTorch and retrieve the pinned file from GitHub if `work/augmentation.py` is absent. No PyG installation is needed.

```sh
python3 -B proof.py
python3 -B verify.py
python3 -B measure.py
```

`verify.py` replaces only the two integer draws with deterministic inputs and exhausts 5,082 ordered edge-pair and flip choices over the 21 base states in the pinned routine. Their transition counts match the independent enumerator. It also checks the reduction identity on every labeled simple graph on two through five vertices with at least two edges, totaling 1,074 graphs. Of these, 90 have a universal vertex and a valid switch. Results appear in `verification.json`.

The pinned revision is [5022205cc0fe677f78b55d76cbe636f3974afc9a](https://github.com/Raptorly1/pytorch_geometric/commit/5022205cc0fe677f78b55d76cbe636f3974afc9a). The two prototypes are independent local experiments. The PR already uses rejected attempts correctly for uniform stationarity.

A [connected sparse example](SPARSE.md) and a degree-only diagnostic extend the calculation to graphs with no universal vertices.

[Two TU movie datasets](MOVIES.md) contain 27 rows with a directly calculable endpoint.
