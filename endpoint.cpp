// Build in this directory with c++ -std=c++17 -O3 -fPIC -shared endpoint.cpp -o
// endpoint.so
#include "trades.cpp"

extern "C" int endpoint_counts(U n, U m, const U *edges, U N, Bits burn,
                               Bits skip, Bits seed, U *counts, U *observed) {
  if (n < 2 || n > 65535 || N == 0)
    return 4;
  try {
    Graph walk(n, edges, m);
    Generator rng(seed);
    walk.score(observed);
    vector<U> row(n);
    std::fill(counts, counts + n, 0);
    for (U i = 0; i < N; ++i) {
      for (Bits t = i == 0 ? burn : skip; t; --t)
        walk.step(rng);
      walk.score(row.data());
      for (U k = 0; k < n; ++k)
        counts[k] += row[k] >= observed[k];
    }
    return 0;
  } catch (int e) {
    return e;
  } catch (...) {
    return 5;
  }
}
