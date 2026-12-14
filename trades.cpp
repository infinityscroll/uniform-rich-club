// C++17. Portable across 64-bit GCC and Clang. See math.md for the test design.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>
using Bits = uint64_t;
using U = uint32_t;
using std::vector;
struct Generator {
  std::mt19937_64 engine;
  explicit Generator(Bits seed) : engine(seed) {}
  // Multiply-and-reject uniform reduction. All limits are positive.
  Bits below(Bits n) {
    auto x = __uint128_t(engine()) * n;
    if (Bits(x) < n) {
      const Bits leftover = -n % n;
      while (Bits(x) < leftover)
        x = __uint128_t(engine()) * n;
    }
    return Bits(x >> 64);
  }
};
struct Graph {
  const U n, stride;
  vector<Bits> a;
  vector<U> degrees, singles;
  Graph(U n_, const U *edges, U m)
      : n(n_), stride((n + 63) / 64), a(size_t(n) * stride, 0), degrees(n, 0),
        singles(n) {
    for (size_t e = 0; e < m; ++e) {
      U x = edges[2 * e], y = edges[2 * e + 1];
      if (x >= n || y >= n || x == y || (row(x)[y >> 6] & bit(y)))
        throw 1;
      row(x)[y >> 6] |= bit(y);
      row(y)[x >> 6] |= bit(x);
      degrees[x]++;
      degrees[y]++;
    }
  }
  Bits *row(U x) { return &a[size_t(x) * stride]; }
  static Bits bit(U k) { return Bits(1) << (k % 64); }
  void step(Generator &rng) {
    Bits t = rng.below(Bits(n) * (n - 1));
    U i = U(t / (n - 1)), j = U(t % (n - 1));
    if (j >= i)
      ++j;
    Bits *ri = row(i);
    Bits *rj = row(j);
    U q = 0, s = 0;
    for (U b = 0; b < stride; ++b) {
      Bits mask = ri[b] ^ rj[b];
      if (b == (i >> 6))
        mask &= ~bit(i);
      if (b == (j >> 6))
        mask &= ~bit(j);
      q += __builtin_popcountll(ri[b] & mask);
      while (mask) {
        singles[s++] = 64 * b + __builtin_ctzll(mask);
        mask &= mask - 1;
      }
    }
    if (q == 0 || q == s)
      return;
    // Ordered sampling without replacement. Forced suffixes use no RNG draws.
    for (U k = 0; k < s; ++k) {
      U v = singles[k];
      bool take = q == s - k || (q > 0 && rng.below(s - k) < q);
      q -= take;
      Bits mask = bit(v);
      if (bool(ri[v >> 6] & mask) == take)
        continue;
      ri[v >> 6] ^= mask;
      rj[v >> 6] ^= mask;
      row(v)[i >> 6] ^= bit(i);
      row(v)[j >> 6] ^= bit(j);
    }
  }
  void score(U *out) {
    std::fill(out, out + n, 0);
    for (U i = 0; i < n; ++i) {
      U d = 0;
      for (U b = 0; b < stride; ++b) {
        Bits mask = row(i)[b];
        d += __builtin_popcountll(mask);
        while (mask) {
          U v = 64 * b + __builtin_ctzll(mask);
          mask &= mask - 1;
          if (v >= n || v == i || !(row(v)[i >> 6] & bit(i)))
            throw 2;
          if (i < v)
            ++out[std::min(degrees[i], degrees[v]) - 1];
        }
      }
      if (d != degrees[i])
        throw 3;
    }
    for (U j = n - 1; j > 0; --j)
      out[j - 1] += out[j];
  }
};
extern "C" int ranks(U n, U m, const U *edges, U N, Bits skip, Bits seed,
                     U *index, U *hist) {
  if (n < 2 || n > 65535 || N < 1)
    return 4;
  try {
    Graph obs(n, edges, m);
    Generator rng(seed);
    U mid = U(rng.below(N));
    *index = mid;
    obs.score(hist + size_t(mid) * n);
    for (int dir : {-1, 1}) {
      Graph walk = obs;
      for (int64_t j = int64_t(mid) + dir; j >= 0 && j < N; j += dir) {
        for (Bits k = 0; k < skip; ++k)
          walk.step(rng);
        walk.score(hist + size_t(j) * n);
      }
    }
    return 0;
  } catch (int e) {
    return e;
  } catch (...) {
    return 5;
  }
}
