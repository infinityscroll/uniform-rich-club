# What the two algorithms compute

Research draft, 14 December 2026. These derivations and implementations were developed with AI. They require independent review. No claim of priority is implied.

## Uniform reference population

Label the vertices. Keep every vertex degree fixed and average over all simple undirected graphs satisfying those constraints. At a degree threshold t, let H contain the vertices of degree strictly above t. Its size is fixed. The ratio of observed to mean internal edge counts is therefore the ratio of observed to mean densities. The upper tail includes all ties. The [NetworkX function](https://networkx.org/documentation/stable/_modules/networkx/algorithms/richclub.html) reports ratios only.

Strip isolates and universal vertices repeatedly. All incidences of a stripped vertex are predetermined when it is removed. Each smaller realization extends uniquely to the full labeled graph. No legal swap can change those fixed incidences. The retained degrees all decrease by the same amount, and an internal edge count changes by a known constant. For a ratio restore this constant in both numerator and denominator. A tail probability is unchanged. If either side of a split has fewer than two remaining vertices the score is fixed by the degree sums.

## Two exact histograms without listing all graphs

In [census.cpp](census.cpp) one polynomial counts realizations by internal edge total. The other weights each graph by its number of legal single switches M. Mark the smaller side of the threshold split. If that is the low side, convert its internal edge count to the high side by adding the sum of high degrees minus the edge count m. This follows by subtracting the degree-sum identities for the two sides.

For a fixed unordered pair u,v, let q and r be the counts of neighbors exclusive to each endpoint, excluding u and v. Any choice of one exclusive neighbor from each side permits an exchange. Each switch has two such representations, corresponding to the two choices of opposite endpoints of its alternating four-cycle. Hence

    M = (1/2) sum over unordered vertex pairs of q r.

Compute the contribution for one fixed pair of each degree type. Multiply by the number of unordered pairs of that type. We can obtain the ordinary histogram from the first pair alone by counting each completion once.

Fix the pair's edge indicator e. In a block of s other labels of equal degree d and mark c, choose b labels adjacent to both endpoints and w adjacent to one. The block multiplicity is C(s,b) C(s−b,w). Their residual degrees are d−2, d−1 and d for double, single and untouched respectively. Let T be the number of double neighbors over all blocks. Then q=dᵤ−e−T and r=dᵥ−e−T. The total number of singles must be q+r. If a are marked singles and f are unmarked singles, assigning j marked singles to u costs C(a,j) C(f,q−j). With endpoint marks cᵤ,cᵥ and b' marked double neighbors, the exponent contributed by the two rows is

    e cᵤ cᵥ + (cᵤ+cᵥ) b' + cᵤ j + cᵥ (a−j).

After these two rows, memoize by the two sorted lists of positive residual degrees, one per mark. Choose a fixed representative of a largest residual degree. For each block of s equally marked equal-degree labels choose i of them as neighbors, multiplying by C(s,i) and decreasing their residual degrees. Require the sum of choices to be the representative's degree. Increase the exponent by the number of marked neighbors if the representative is marked. The empty list contributes one. All residual states represent fixed labeled vertices, so choosing the representative adds no factor.

The program accepts at most 17 residual vertices. At j remaining potential neighbors a row has at most C(j, floor(j/2)) choices. Their product over j=1,…,16, multiplied by C(17,2)·17² for the pre-division sum of weights, uses 122 bits. The terms are nonnegative. The first two rows have at most 4^15 assignments per fixed edge indicator, and later single-row multiplicities fit in 64 bits. Residual keys after the pair have at most 15 positive 4-bit entries. Counters use unsigned 128-bit arithmetic. Time and memory can grow exponentially.

## Why successful swaps can fail or give a different law

The [NetworkX 3.7 swap code](https://github.com/networkx/networkx/blob/networkx-3.7/networkx/algorithms/swap.py) chooses each source proportional to degree then a uniform neighbor. In ideal arithmetic, every directed edge is equally likely. Four ordered oriented proposals realize each allowed switch. Ignoring unsuccessful proposals makes the uncapped jump chain uniform over a graph's switch neighbors, with stationary mass proportional to M by detailed balance. This statement concerns the invariant law. A fixed finite walk with an attempt cap has additional effects.

For a clique of h vertices and two other vertices forming an edge, the degrees force the original graph or a clique with one missing edge whose endpoints each receive a distinct leaf. The first graph has h(h−1) neighbors. Each of the h(h−1) others has 2h−2 neighbors from restoring the edge, swapping leaf attachments, or moving one missing endpoint. The tail for the intact clique is 1/(1+h(h−1)) under uniformity and 1/(2h−1) under successful-swap weighting. This explains both observed configurations.

For an upper bound on timely completion, there are

    D = (2m)² − 2 sum of squared degrees + 2m

ordered proposals after excluding identical sources and identical targets. These are the trials NetworkX counts. Their success chance is 4M/D. An upper bound on M comes from the pair formula. On n residual vertices and a proposed endpoint edge e the common neighbor count is at least max(0,dᵤ+dᵥ−2e−(n−2)). Insert this minimum into q r, maximize separately over e, sum over pairs, then halve. Another upper bound counts twice the disjoint unordered edge pairs. Use the smaller. For p the resulting upper bound on 4M/D below 1/10, coupling every counted attempt to an independent uniform draw bounds completion of Qm swaps in 10Qm trials by

    exp(−10Qm · KL(Bernoulli(1/10) || Bernoulli(p))).

The conditional chance bound applies at every step. A zero upper bound makes completion impossible. [cap](normalize.py) reports the base-10 logarithm using floating-point arithmetic, with None for impossibility. This is a diagnostic for the 3.7 implementation. It does not assume equilibrium.

## How the recent mathematics changes the calculation

[OpenAI's switch-chain paper, Corollary 7.3](https://github.com/openai/math/blob/main/preprints/Polynomial-Mixing-of-the-Switch-Chain-for-Every-Graphical-Degree-Sequence-September-25-2026/main.pdf#page=16) gives a Poincaré inequality for a sum of pair projections. Dividing by C = n(n−1)/2 gives a gap of at least 1/C for a uniform random undirected Curveball trade. [Short, Theorem 1.1](https://github.com/sevenevesai/SharpSwitchGap) improves this to 2/C. We use 2C trades per retained state with the former and C with the latter. Both give centered contraction below 1/7. Retain self-transitions. The [serial test](math.md) uses this number directly for its rank error budget. The [one-ended test](endpoint.md) uses it for a burn and corrected p-value on a single trajectory. The exact counter and attempt calculation above do not need the recent theorems.

## Fixed-input accuracy of the normalized curve

For completeness [accuracy.py](accuracy.py) also bounds the error of the denominator in the actual serial estimator that includes the input. For one threshold let [L,U] contain all feasible edge counts after restoring the constant offset. Use the degree-sum bounds in [math.md](math.md). Rescale to [0,1] unless the score is constant. Fix an arbitrary observed graph and its position in the serial path of N states. Write B for the pairing or subset bound on the number of realizations from [endpoint.md](endpoint.md). Choose K ≥ 1 satisfying

    49^K ≥ 9 N^4 (B−1).

Account for the observation and positions at distances less than K by a deterministic error at most (2K−1)/N. On each remaining side the distribution of its first retained state has total variation distance at most sqrt(B−1)/(2·7^K) from stationarity by L² contraction. Each side evolves by the same kernel. Conditional on the center, the sides are independent. Their joint law is within sqrt(B−1)/7^K of two independent stationary paths. Under the latter law the variance of the centered sum over both remaining sides divided by N is at most 1/(3N), using the geometric covariance sum in the endpoint proof. The squared normalized error lies in [0,1], so the comparison costs at most 1/(3N²) in mean squared error. By the triangle inequality, the denominator RMS is at most

    (U−L) min(1, (2K−1)/N + sqrt((N+1)/(3N²))).

For observed x and L>0, multiply by x/L² for a ratio RMS bound since both denominators are at least L. These are conservative bounds on repeated simulations of a fixed input under exact random draws. They can be too wide to be useful. A single run can have greater error. The separate target in the sampling API is for the individual upper rank averaged under the null.
