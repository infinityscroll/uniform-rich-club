# Testing the endpoint theorem against a close predecessor

AI-generated research addendum, 14 December 2026. The argument below is for review. It supplements [the endpoint calculation](endpoint.md) without changing the implemented test.

## What is inherited

[Barber and Pananjady, arXiv 2510.02471v2](https://arxiv.org/html/2510.02471v2), Definitions 1 and 2 and Theorem 1, introduce deletion and rotation of blocks and a coverage penalty based on the total variation of the switched samples. For stationary β-mixing sequences their Proposition 1 already implies an O(log m / m) bound under exponential decay, and their Theorem 2 gives a lower bound for a specified mixing class. An O(log m / m) claim alone therefore carries no priority. [Zheng and Proutiere, ICML 2024](https://proceedings.mlr.press/v235/zheng24j.html) also study Markovian conformal coverage. The single burn and stationary variance calculation in the endpoint note use elementary Markov chain bounds. The technical question here is whether a similar rate holds under the weaker strong-mixing assumption, or with explicit spectral-gap constants independent of graph state count.

## A direct separation of the displayed guarantees

Use the stationary real score obtained by coding countably many independent sign chains as binary digits, as in [the endpoint proof](endpoint.md). Each sign is retained with probability r in (0,1), otherwise refreshed fairly. At lag h the empirical cross-products of the first D pairs of coordinate signs converge almost surely to r^h as D grows. Strong mixing is bounded by r^h/4 by the orthogonal expansion there.

For m scores, fix 0 ≤ τ ≤ m−3 and 1 ≤ j ≤ m−1−τ. Set d=m−τ−j. The switched score vectors from Definition 1 are

    Δ⁰ = (S₁,…,S_d, S_{m−j+1},…,S_m),
    Δ¹ = (S_{j+τ+1},…,S_m, S₁,…,Sⱼ).

The time gaps between first and last components are m−1 and τ+1 respectively. Their limiting cross-products are distinct. Thus the two laws are mutually singular and the associated switch coefficient is 1. The average coefficient plus τ/m is at least (m−1)/m. For τ ≥ m−2, the deletion term alone costs at least 1−2/m. Consequently the optimized penalty in their Theorem 1, applied directly to these scores, is at least 1−2/m. Our α-mixing guarantee vanishes. This comparison concerns the stated bounds. A further transformation of the scores, followed by an argument controlling the change in ranks, might also overcome this obstacle.

An elementary finite-dimensional version uses D independent bit chains. When d and j are positive and τ ≤ m−3, the test distinguishing the two endpoint cross-products at their midpoint has each error probability at most 4/(D(r^(τ+1)−r^(m−1))²) by Chebyshev. Thus the separation also obstructs any uniform bound on the raw switch penalty over all state sizes using only these spectral contractions.

## A sharper bound by comparing just the rank event

This proof adapts the deletion and rotation of Barber and Pananjady. It applies to a stationary scalar time series at evenly spaced times, with a single endpoint to test. It is separate from the unequal initial burn in the graph implementation.

Write α(h) for the maximal absolute covariance of two event indicators from past and future at least h time units apart. Let R be the endpoint's upper rank divided by m, counting ties and the endpoint itself. For integers 0 ≤ τ ≤ m−1 and D ≥ 1,

    Pr{R ≤ u} ≤ u + τ/m + 2^(−D)
                    + 4(2D+1)√(2m) α(τ+1),          0 ≤ u ≤ 1.

If the maximal correlation of these blocks is at most ρ(h), the final term may be replaced by (2D+1)√m ρ(τ+1). For a stationary Markov chain with centered L² operator norm γ this applies with ρ(h)=γ^h by conditioning on block endpoints. Either bound yields O(log m / m) for exponential decay by taking D=⌈log₂ m⌉ and τ a sufficiently large multiple of log m. For polynomial decay one can minimize against the alternative strong-mixing bound in the endpoint note.

### Proof

Set k=⌊mu⌋. For each j, deleting τ entries can only reduce the tested rank. For an interior j as above write both Δ vectors as (A,B) with lengths d and j. Their block marginals agree by stationarity, but the dependence may differ. Within each vector the blocks are separated in time by at least τ+1 in one direction or the other.

Let b be the last score of B and q=k−#{scores in B at least b}. The event that the last rank of (A,B) is at most k is impossible when q<0 and automatic when q≥d. These cases depend on B alone. For 0≤q<d the event is

    a_q(A) < b,

where a_q is the (q+1)-st largest score of A. For each q of positive probability write F_q for the marginal CDF of b conditional on that q. Attach an independent uniform tie mark to B and take U uniform within [F_q(b−),F_q(b)] given b,q. Then U is uniform on [0,1] conditional on q. We have

    {F_q(a_q) < U} ⊆ {a_q < b} ⊆ {F_q(a_q) ≤ U}.

These inclusions require only monotonicity, even for dependent blocks and singular laws. Quantize both F_q(a_q) and U to D bits by flooring 2^D times the value and clipping into [0,2^D−1]. Strict comparison of the integers implies acceptance, and acceptance implies weak comparison. Under the common product law of A,B the two comparisons differ with probability at most 2^(−D) since U is conditionally uniform and independent of A given q. Null-probability q may be omitted.

Each strict comparison is a union over the D possible first unequal digits. At a single digit the event is a union of rectangles indexed by q and the common prefix. The A-side requires that prefix and digit 0 in its q-specific integer. The B-side requires that q, that prefix and digit 1. B-side sets are mutually disjoint. Each A lies in at most d of its sets, at most one per q. The extra equality event for weak comparison has the same structure using the full bit string. Independent tie marks on B do not increase the mixing coefficient by conditioning on the mark.

For such a family (Aᵢ,Bᵢ), the difference from product probability equals the sum of the indicator covariances. Under a maximal-correlation bound, Cauchy–Schwarz and the two multiplicity bounds give ρ(τ+1)√d. For α-mixing assign independent random signs σᵢ to the rectangles. On the A side sum the signs of its active rectangles and pad with additional independent dummy signs to exactly d terms. Take the sign of this sum, with value zero at zero, to obtain g(A). Let h(B) equal the sign assigned to B's unique active rectangle or zero if none. For every fixed A,B,

    E_signs g(A)h(B) = c_d ∑ᵢ 1_{Aᵢ}(A) 1_{Bᵢ}(B),
    c_d = E|σ₁+⋯+σ_d|/d ≥ 1/√(2d).

The identity follows by symmetry among the d signs and independence of an inactive sign. For d=2ℓ or 2ℓ+1 the factor equals binom(2ℓ,ℓ)/4^ℓ by conditioning on the other d−1 signs. For ℓ≥1 this is at least 1/(2√ℓ) by induction since its successive ratio is (2ℓ+1)/(2ℓ+2) ≥ √(ℓ/(ℓ+1)). For d=1 it is 1. For each fixed sign assignment both functions lie in [−1,1], giving covariance at most 4α(τ+1) in absolute value by integrating their level sets. Average over the signs under the joint and product laws, then divide by c_d. Each digit or equality event therefore costs at most 4√(2d) α(τ+1).

Bound the weak comparison under Δ⁰ by its product probability plus D+1 such errors. Bound the strict comparison under Δ¹ below by its product probability minus D errors. The difference of the product probabilities costs at most 2^(−D). For the remaining j≥m−τ, use the two contiguous length-(m−τ) segments ending at m and j, whose laws agree by stationarity. In every case restoring the τ deleted scores increases the rank at j by at most τ. Average over all j. On any path at most k+τ locations have upper rank at most k+τ, proving the stated inequality.

## Direct checks

Run `python3 challenge.py` in this directory. The [saved results](challenge.json) cover 922,644 rank comparisons on short ternary score lists and 65 direct checks of the majority-sign identity through d=10. For the bit example with r=1/4 and m=1,024, the new strong-mixing penalty with D=10 and τ=9 is below 0.010672, while the direct switch penalty is at least 0.998046875. These are calculations of mathematical bounds. They do not estimate the actual coverage loss in the example.

## Scope check

For successive future simulations after an extra burn, the endpoint implementation uses its separate two-sided conditional count argument. The equal-spacing argument above does not license rotation across the longer gap. The fixed-input error target assumes an exact invariant kernel and the stated norm bound. It controls RMS over independent simulation randomness, while type-I error of the corrected rank averages the observed graph under the specified null. Research priority remains unverified.
