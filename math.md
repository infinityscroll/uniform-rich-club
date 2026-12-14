# How accurately does a serial Monte Carlo test reproduce the population rank?

AI-generated research note, 14 December 2026. This is a proposed result for independent review. Originality and priority are unestablished.

## A rank error bound that accounts for ties

Let a finite reversible Markov kernel preserve a probability law π. On centered functions assume its operator norm is at most ρ ≤ 1. Fix a real score before looking at the sample. Under the null the observation has law π. Choose its location J uniformly in a path of length N independently of the observation, simulate to the left and right independently using the kernel and include the observation. In this note N counts states. By detailed balance each J yields the same stationary path law. In particular J is uniform conditional on the ordered path.

This is the serial method of [Besag and Clifford (1989)](https://doi.org/10.1093/biomet/76.4.633), reviewed by [Howes](https://arxiv.org/abs/2310.04924). Conditional on the path, ranking the score at J among all N scores, giving a tie its largest rank, yields a conservative p-value. Large scores rank first. For any level α at most floor(Nα) locations have rank at most Nα. This validity requires no mixing bound.

The quantitative question is how close a reported rank is to its ideal population value at the observed score. Write pᵢ for the population probabilities of the score levels in decreasing order and qᵢ for their empirical frequencies. At level i define the upper rank as all mass above or at i, and the midrank as all mass above plus half the mass at i. Their errors are empirical minus population, evaluated at the random observation. Set

    τ = 1 + 2 Σ_{h=1}^{N−1} (1−h/N) ρ^h
    V = τ (1−Σᵢ pᵢ²) / (6N).

**Claim.** Under the null,

    E[ midrank error² + (qᵢ − pᵢ)²/12 ] ≤ V
    E[ upper rank error² ] ≤ 4V.

Here i in the expectation is the score level of the observation. The first inequality is exact for the stationary chain that keeps the old state with probability ρ and otherwise refreshes independently from π. The midrank is an accuracy summary. Use the upper rank for conservative testing.

### Proof

Put Δᵢ = qᵢ − pᵢ and let xᵢ be the cumulative sum of Δ through level i, starting at x₀ = 0. The upper rank error is xᵢ and the midpoint error is Dᵢ = (xᵢ₋₁ + xᵢ)/2. Write

    Aᵢ = ∫₀¹ (xᵢ₋₁ + zΔᵢ)² dz = Dᵢ² + Δᵢ²/12.

There is an exact change of weights. Multiplying by Δᵢ gives (xᵢ³ − xᵢ₋₁³)/3. The sum telescopes because the final cumulative error vanishes. Therefore

    Σᵢ qᵢ Aᵢ = Σᵢ pᵢ Aᵢ.

The left side averages over the random observation location conditional on the path. On the right, for fixed i and z the integrand is squared estimation error for the mean of a fixed function f taking value 1 on levels above i, z at i and 0 below. Its variance as a path average is at most τ Varπ(f)/N. Indeed a pair separated by h steps has covariance at most ρ^h Varπ(f) by the norm assumption. Summing over ordered pairs proves the estimate, with equality for the refresh kernel.

Integrate Varπ(f) in z and sum with weights pᵢ. Put aᵢ = Σ_{j<i}pⱼ. The mean of f is u = aᵢ + zpᵢ, and its variance is u(1−u) − pᵢ z(1−z). The intervals [aᵢ,aᵢ+pᵢ] partition [0,1]. Hence the result is 1/6 − Σᵢ pᵢ²/6. This proves the first inequality. Finally 4Aᵢ − xᵢ² = (2xᵢ₋₁ + xᵢ)²/3 ≥ 0, proving the second.

The change of weights also works for any continuous loss ℓ applied to xᵢ₋₁+zΔᵢ in place of the square. Multiplication by Δᵢ then telescopes a primitive of ℓ. Here the square permits the explicit spectral estimate.

## Specialization to a graph with fixed labeled degrees

All simple undirected realizations are equally likely under the null. Forget isolates, which are fixed. For n active vertices choose a uniform unordered pair. Keep their mutual edge and shared neighbors unchanged. Of the s other vertices adjacent to exactly one endpoint, choose a uniform subset of the original size r assigned to the first endpoint and give the rest to the second. This is an undirected Curveball trade. Each pair gives a uniform conditional expectation on a partition of the realizations. The average kernel is self-adjoint and positive semidefinite. Self transitions are part of the law.

Let C = n(n−1)/2. For n ≥ 4 with multiple realizations, [OpenAI result 131, Corollary 7.3](https://github.com/openai/math/blob/main/preprints/Polynomial-Mixing-of-the-Switch-Chain-for-Every-Graphical-Degree-Sequence-September-25-2026/main.pdf#page=16) gives gap at least 1/C by dividing the summed projection inequality by C. [Mark T. Short, Theorem 1.1](https://github.com/sevenevesai/SharpSwitchGap) sharpens this to 2/C. Thus at stride s the displayed norm condition holds with ρ = (1−g/C)^s for g = 1 or 2 respectively. The one-realization case is constant. The application assumes the cited bounds. We have not replayed the formalizations.

### Running budget

Take stride C with Short or 2C with the earlier bound. Then ρ ≤ exp(−2) < 1/7 and τ ≤ (1+ρ)/(1−ρ) < 4/3. If a score can take at most L values, its collision probability Σᵢ pᵢ² is at least 1/L. To target null RMS error ε of an individual upper rank, it suffices to take

    N = max(1, ceiling(8(1−1/L)/(9 ε²))).

The number of trades is (N−1) times the stride. No factor involving the number of graph realizations is required. This is a direct use of the recent gap results in choosing a computational budget. It makes no claim of exact uniform sampling from an arbitrary initial graph. The root mean square bound averages over observations drawn under the null, path randomization and observation location. It is neither a fixed-graph confidence interval nor a guarantee on power under an alternative.

For each rich-club threshold k use the number of edges internal to the vertices of degree above k. Their count a and total degree D are fixed. Write b = n−a and m for the number of edges. Any such score lies between

    max(0, D−m, ceiling(Σ_{d>k} max(0,d−b)/2))
    and min(m, floor(Σ_{d>k} min(d,a−1)/2)),

where degrees are listed with multiplicity. This follows from the degree sums inside and outside the set and the possible numbers of neighbors for each member. The implementation uses the largest resulting support size among thresholds for planning. This gives an error bound for each fixed threshold individually. In the output, null_rms is the looser generic calculation before using any score support information. The per-threshold rms values apply the support bound.

### A single test across thresholds

Compute at every path location its conservative empirical upper rank for every threshold. For each location take its smallest rank. Report the fraction of locations whose minimum is at most the observed minimum. The same uniform-location argument proves validity even when thresholds are correlated. This is a single global test, with no assertion that its error meets the pointwise RMS target. Likewise the descriptive enrichment ratio uses a path average in its denominator, with no stated error guarantee. A ratio with a vanishing denominator is undefined.

See [the implementation](clubtest.py) and [the check](validate.py). The check weights all 53,424 ordered paths across the specified small refresh processes exactly using rational arithmetic. The resulting equalities illustrate the argument. They cannot establish research priority.
