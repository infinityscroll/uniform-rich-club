# A one-ended graph test with fixed-input precision

Research proposal, 14 December 2026. Both results below need independent review. Priority is open.

Fix a real score before sampling. For a stationary finite-state Markov kernel P with invariant law π assume centered L²(π) contraction at most γ < 1. Here and below a null observation X has law π. Start at X and collect Y₁,…,Y_N after T, T+s, …, T+(N−1)s steps with s positive. Use

    R = (1/N) ∑ᵢ 1{S(Yᵢ) ≥ S(X)},    p(x) = π{z : S(z) ≥ S(x)}.
    ρ = γ^s,    V = (1+ρ) / (4N(1−ρ)).

The same path estimates p(x) for any fixed x, including one chosen by an adversary. Validity of the p-value below refers to the null law of X. Accuracy refers separately to randomness of simulation conditional on each fixed input.

## Fixed-input precision after one burn

Suppose 1/π(x) ≤ B. Then

    E[(R−p(x))² | X=x] ≤ V + γ^T √((B−1)V).

Indeed, freeze the threshold at S(x). Under a stationary start for Y₁ the fixed-indicator average has squared error at most V in expectation. Lag-u covariance is at most ρ^u/4 by contraction. Conditional on Y₁ let g be expected squared error over the rest of the trajectory. Then 0 ≤ g ≤ 1 and Varπ(g) ≤ Eπ g ≤ V. The initial point density minus one has L² norm √(1/π(x)−1). Cauchy–Schwarz against P^T(g−Eπ g) proves the bound. The stationary calculation also permits replacing 1/4 by p(x)(1−p(x)) when known.

## A conservative p-value from the same one-ended path

Fix integers h ≥ 1 and 0 ≤ q < N. If the score has at most L values define

    c = (q+2h−1)/N
        + √(L−1)(γ^T ρ^q/2 + ρ^h)
        + L √N ρ^(2h)/2.

For any positive integer M one may instead use the same expression with L replaced by M and an additional 1/M, regardless of the number of levels. **Under the null, min(1,R+c) is a valid p-value.** One may minimize over these deterministic bounds before simulating. Its fixed-input RMS error is bounded by the square root of the preceding MSE bound plus c by the triangle inequality. Use R itself for estimation.

### Proof for finite scores

For integer k compare the event R ≤ k/N to an internal rank. Fix j in 1,…,N. Delete i ≤ q and |i−j|<h from the count. At most d=q+2h−1 terms disappear. Let E(t) be the event that at most k of the remaining scores are ≥ t. Dropping terms can only enlarge the original rejection event.

First replace the tested threshold S(X) by an independent draw from its stationary distribution. Write p_t=π(S=t) and f_t=1{S=t}. By stationarity the path alone has the stationary law. The difference of rejection probabilities for E is

    ∑ₜ Cov(fₜ(X), 1{E(t)}).

For each t the second factor depends only on times at least T+qs from X. By conditioning on the state at T+qs and applying contraction its covariance is at most √(p_t(1−p_t)) γ^Tρ^q/2 in absolute value. This includes an empty retained set. Summing uses ∑ₜ√(p_t(1−p_t)) ≤ √(L−1) by Cauchy–Schwarz.

Next compare this independent threshold with S(Yⱼ). Given Yⱼ=y the retained past and future counts are independent. For fixed t let μ_y(a) be the conditional past-count mass and G_y(b) the conditional future-count CDF. Omit subscripts for their stationary marginals, and write δ for conditional minus marginal. Then

    H(y) = Pr(E(t) | Yⱼ=y) = ∑ₐ μ_y(a) G_y(k−a).

Expand into a constant, two linear terms and one product of deviations. Each linear term is the centered conditional expectation given Yⱼ of a [0,1]-valued function of just one side, such as G(k−past count). Its L² norm is at most ρ^h/2 since all retained states are at least h strides away. On the past side the adjoint chain has the same contraction norm. Empty sides give zero deviations. For the product term, summing over at most N possible past counts,

    ∑ₐ E δμ_y(a)² ≤ ρ^(2h) ∑ₐ μ(a)(1−μ(a)) ≤ ρ^(2h),
    ∑ₐ E δG_y(k−a)² ≤ N ρ^(2h)/4.

Cauchy–Schwarz bounds E|∑ₐ δμ_y(a)δG_y(k−a)| by √N ρ^(2h)/2. Thus |Cov(fₜ(Yⱼ),H(Yⱼ))| is at most √(p_t(1−p_t)) ρ^h plus this product bound, using |fₜ−p_t| ≤ 1. Summing over t proves the two remaining dependence terms.

Restoring the deleted observations, E(S(Yⱼ)) implies that Yⱼ has full upper rank ≤ k+d. Average over j uniformly. For each realized path at most k+d locations satisfy that inequality, even with ties. We conclude Pr(R ≤ k/N) ≤ k/N+c. Taking k=floor(N(α−c)) for α<1 proves the assertion, with negative k giving an empty event.

### Number of levels can be arbitrary

Independently attach uniform tie-breaking marks to every position, including the observation. Use the population upper-tail quantile with uniform interpolation through each atom. The resulting U values are individually uniform on [0,1], with smaller values corresponding to larger scores. The enlarged kernel has the same contraction bound since it refreshes the mark independently. If T=0, take distinct marks at the observation and first path position and use the trivial first-step norm bound 1. The actual upper rank counts every tie and dominates the randomized rank.

For the observed quantile round down to the nearest multiple of 1/M. The event that at most k retained quantiles are at most this threshold grows under rounding down. Apply the first covariance comparison to the M equal bins. With independent uniform bin index, moving from lower to upper endpoints costs at most 1/M in probability because the events are nested and the sum telescopes. Apply the second comparison at the upper endpoints with the bin containing Uⱼ. Rounding up makes the event smaller than at the true Uⱼ. Average internal ranks as before. The quantiles and tie marks are proof devices only.

## A broader version for strongly mixing scores

Suppose the null scores themselves form a strictly stationary process. Let α(u) be the supremum of absolute covariances of event indicators from past and future blocks separated by at least u time units, taking α(0)=1 for convenience. No Markov assumption is required. A conservative correction is

    (q+2h−1)/N + L α(T+qs) + 3LN α(hs),

again allowing replacement of L by M at additional cost 1/M. For each threshold the first comparison uses the definition of α. For the second, split E(t) into at most N disjoint rectangles A∩B where A specifies the past count a and B the future count ≤ k−a. With F the central-bin event, expand

    Cov(1_F,1_A 1_B)
      = Cov(1_A,1_F 1_B) + Pr(A) Cov(1_F,1_B) − Pr(F) Cov(1_A,1_B).

Each term is at most α(hs) in absolute value. Independent tie marks preserve these bounds for separated blocks by conditioning on the marks or integrating [0,1]-valued conditional probabilities. For exponentially decaying α, choosing M=N and h=q proportional to log N yields O(log N/N) correction at fixed stride even for T=0. This also covers a held-out last score by reversing the stationary process.

In fact replace 3N by min(3N, 10⌈log₂(2N+1)⌉). For 0≤k≤N write the event as a strict integer comparison a < b where a is the retained past count and b = k+1 minus the retained future count. Both belong to [1−N,N+1] since at most N−1 locations survive. Shift into [0,2N] and expand in D=⌈log₂(2N+1)⌉ binary digits. At each possible first differing digit, the comparison is a disjoint union of rectangles indexed by their common prefix. The left sets Aᵢ are pairwise disjoint at that digit and so are the right sets Bᵢ. With independent fair signs σᵢ, the indicator of this union equals

    E_σ [(∑ᵢ σᵢ 1_{Aᵢ}) (∑ᵢ σᵢ 1_{Bᵢ})].

Each parenthesis lies in [−1,1]. For fixed signs apply the preceding covariance identity to these two bounded functions in place of the two indicators. For separated blocks, covariances of functions bounded in intervals of lengths c and d are at most cd α(hs) in absolute value by integrating their level sets. The three terms therefore cost 4, 2 and 4 times α(hs), respectively. Sum over the D digits. For example, if α(t)=O(t^(−a)) with a>0, fixed stride and arbitrary scores, take h=q of order (N² log N)^(1/(a+2)) and M of order N/h to obtain O((log N/N^a)^(1/(a+2))) without any total-variation hypothesis.

[Barber and Pananjady](https://arxiv.org/abs/2510.02471) obtain related coverage bounds via switch coefficients, with a sharp analysis over β-mixing laws. A spectral-gap bound here avoids paying a total-variation mixing factor depending on state-space size in the *null rank correction*. The separate fixed-input precision bound still has an initialization cost. This note treats a fixed score and makes no guarantee for a predictor learned on the same trajectory. See also [Zheng and Proutiere](https://proceedings.mlr.press/v235/zheng24j.html) for Markovian conformal prediction.

The distinction between dependence assumptions matters. At each time encode a countably infinite vector of independent fair bits in the binary expansion of a real score. At each step and independently across coordinates, retain a bit with probability r in (0,1), otherwise refresh it with a fair bit. This stationary process satisfies α(h) ≤ r^h/4. Indeed finite products of centered sign bits form an orthonormal basis of the product L² space including the empty product. Completeness follows by conditional approximation on finitely many bits and the finite Walsh expansion. The transition multiplies a product of k distinct signs by r^k in conditional expectation. Conditioning on the endpoints separating the two blocks then bounds covariance of any two events by r^h/4. Yet the joint law of just the two scores h steps apart has total variation distance one from its independent product at every finite h. Almost surely the coordinate-wise average of the products of their sign bits converges to r^h under the actual law and zero under independence. Binary-expansion ambiguities have probability zero. Thus the strong-mixing argument applies even where distribution-wide β-mixing fails completely.

## Specialization to Curveball

Use the normalized undirected Curveball kernel on the n active vertices and write C=n(n−1)/2. With the hypotheses of [OpenAI result 131, Corollary 7.3](https://github.com/openai/math/tree/main/preprints/Polynomial-Mixing-of-the-Switch-Chain-for-Every-Graphical-Degree-Sequence-September-25-2026) or [Short's improvement](https://github.com/sevenevesai/SharpSwitchGap), use γ=1−g/C with g=1 or 2 respectively. Self-transitions are required. Set s=2C/g to get ρ≤exp(−2)<1/7 and V≤1/(3N). For a graphical list of degrees dᵢ, the uniform state count is bounded by

    B = floor((2m)! / (2^m m! ∏ᵢ dᵢ!)),   m = ∑ᵢ dᵢ/2.

Each simple realization consumes exactly ∏ᵢ dᵢ! distinct pairings of the half-edges. One can also take the minimum with the corresponding complement bound or the number of unrestricted m-edge graphs. Taking T of order C(log B+log N) suffices for fixed-input RMS O(N^(−1/2)). The total cost is O(C(log B+N)) trades. With T ≥ hs, h=⌈log N⌉+1 and M=N, q=0, the conservative adjustment is O(log N/N) independently of B. For scores with few levels, the unrounded correction is often smaller.

For a null with fixed degrees the schedule and correction may depend on those degrees. A choice depending on the observed graph beyond the conditioned data generally requires another argument. For precision alone, simulations seeded with an independent random seed are understood. Formal bounds presume exact draws from the specified kernel.
