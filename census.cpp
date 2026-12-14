// Exact enumeration of distributions under uniform and move-count weighting.
// N <= 17. Counts use the upper bound in method.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using U = uint64_t;
using Z = __uint128_t;
using Poly = vector<Z>;
U binom[18][18];
string fmt(Z v) {
  string t;
  do {
    t.push_back('0' + int(v % 10));
    v /= 10;
  } while (v);
  reverse(t.begin(), t.end());
  return t;
}
void add(Poly &A, const Poly &b, int h, Z f) {
  if (!f || b.empty())
    return;
  if (A.size() < b.size() + h)
    A.resize(b.size() + h);
  for (size_t i = 0; i < b.size(); ++i)
    A[i + h] += b[i] * f;
}
struct Key {
  U u = 0, v = 0; // Only the first class counts towards the exponent.
  bool operator==(Key t) const { return t.u == u && t.v == v; }
};
struct Hash {
  size_t operator()(Key k) const {
    U t = k.u * 0x9e3779b97f4a7c15ULL + k.v;
    t ^= t >> 30;
    t *= 0xbf58476d1ce4e5b9ULL;
    t ^= t >> 27;
    t *= 0x94d049bb133111ebULL;
    return t ^ (t >> 31);
  }
};
unordered_map<Key, Poly, Hash> memo;
const Poly zero{}, one{1};
struct Block {
  int d, s, c;
};
// Sorted nonzero residual degrees, highest in the low nibble.
int length(U a) { return a ? 16 - __builtin_clzll(a) / 4 : 0; }
int top(U a) { return a & 15; }
void append(U &x, int d, int s) {
  if (d <= 0 || s == 0)
    return;
  assert(d < 16 && length(x) + s <= 15);
  x = (x << (4 * s)) | (((U(1) << (4 * s)) - 1) / 15 * d);
}
const Poly &solve(Key k);
struct Row {
  Block a[16];
  int n = 0;
  void group(int c, U x) {
    while (x) {
      int d = top(x), s = 0;
      do {
        ++s;
        x >>= 4;
      } while (top(x) == d);
      a[n++] = {d, s, c};
    }
  }
  void rec(Poly &ans, int b, int left, int rem, bool marked, Key w, int h,
           U f) const {
    if (b == n) {
      assert(left == 0);
      add(ans, solve(w), h, f);
      return;
    }
    auto [d, s, c] = a[b];
    rem -= s;
    for (int i = max(left - rem, 0); i <= min(left, s); ++i) {
      Key x = w;
      U &t = c ? x.u : x.v;
      append(t, d, s - i);
      append(t, d - 1, i);
      rec(ans, b + 1, left - i, rem, marked, x, h + (c && marked ? i : 0),
          f * binom[s][i]);
    }
  }
};
U reverse_digits(U x) {
  if (!x)
    return 0;
  int m = length(x);
  x = __builtin_bswap64(x);
  x = ((x & 0xf0f0f0f0f0f0f0f0ULL) >> 4) | ((x & 0xf0f0f0f0f0f0f0fULL) << 4);
  return x >> (64 - 4 * m);
}
const Poly &solve(Key k) {
  k = Key{reverse_digits(k.u), reverse_digits(k.v)};
  if (!k.u && !k.v)
    return one;
  int a = length(k.u), b = length(k.v), n = a + b;
  int x = top(k.u), y = top(k.v);
  if (max(x, y) >= n)
    return zero;
  auto it = memo.find(k);
  if (it != memo.end())
    return it->second;
  bool marked = x >= y;
  Key t = k;
  if (marked)
    t.u >>= 4;
  else
    t.v >>= 4;
  Row r;
  r.group(1, t.u);
  r.group(0, t.v);
  Poly val;
  r.rec(val, 0, max(x, y), n - 1, marked, Key{}, 0, 1);
  return memo.emplace(k, std::move(val)).first->second;
}
struct Pair {
  Block a[18];
  int n = 0;
  int du, dv, cu, cv, edge, weight;
  bool keep;
  Poly plain, moves;
  void rec(int j, int both, int nh, int nl, Key k, int hh, U f, int rem) {
    int q = du - edge - both, r = dv - edge - both;
    if (q < 0 || r < 0 || nh + nl > q + r || q + r - nh - nl > 2 * rem ||
        max(q, r) > nh + nl + rem)
      return;
    if (!keep && (!q || !r))
      return;
    if (j == n) {
      assert(nh + nl == q + r);
      auto &block = solve(k);
      if (block.empty())
        return;
      int h = (cu && cv ? edge : 0) + (cu + cv) * hh;
      auto record = [&](int p, U z) {
        if (keep)
          add(plain, block, p, Z(f) * z);
        add(moves, block, p, Z(f) * z * q * r * weight);
      };
      if (cu == cv)
        record(h + cu * nh, binom[nh + nl][q]);
      else
        for (int z = max(0, q - nl); z <= min(q, nh); ++z)
          record(h + (cu ? z : nh - z), binom[nh][z] * binom[nl][q - z]);
      return;
    }
    auto [d, s, c] = a[j];
    for (int v = 0; v <= min({s, q, r, (d >= 2 ? s : 0)}); ++v) {
      for (int w = 0; w <= min(s - v, q + r - 2 * v - nh - nl); ++w) {
        // Two adjacent groups may overlap after residual degrees drop by 2.
        // Keep the combined list sorted even when this happens.
        Key t = k;
        U &key = c ? t.u : t.v;
        int pull = 0;
        while (key && top(key) < d) {
          assert(top(key) == d - 1);
          ++pull;
          key >>= 4;
        }
        append(key, d, s - v - w);
        append(key, d - 1, pull + w);
        append(key, d - 2, v);
        rec(j + 1, both + v, nh + c * w, nl + (1 - c) * w, t, hh + c * v,
            f * binom[s][v] * binom[s - v][w], rem - s);
      }
    }
  }
};
int main() {
  for (int i = 0; i <= 17; ++i)
    for (int j = 0; j <= i; ++j)
      binom[i][j] =
          j == 0 || i == j ? 1 : binom[i - 1][j - 1] + binom[i - 1][j];
  int n, k;
  while (cin >> n >> k) {
    assert(n <= 17 && k >= 2 && k <= n - 2);
    vector<int> d(n);
    int shift = 0, vol = 0;
    for (int i = 0; i < n; i++) {
      cin >> d[i];
      assert(d[i] >= 1 && d[i] <= n - 2 && (!i || d[i - 1] >= d[i]));
      vol += d[i];
      if (i < k)
        shift += d[i];
    }
    assert(d[k - 1] != d[k] && vol % 2 == 0);
    bool flip = k > n - k;
    shift = flip ? shift - vol / 2 : 0;
    vector<Block> a;
    for (int i = 0; i < n; i++) {
      if (i == 0 || d[i] != d[i - 1])
        a.push_back({d[i], 1, (i < k) ^ flip});
      else
        ++a.back().s;
    }
    if (memo.size() > 1700000)
      memo.clear();
    Pair p;
    bool first = true;
    for (int i = 0; i < int(a.size()); ++i)
      for (int j = i; j < int(a.size()); ++j) {
        if (i == j && a[i].s < 2)
          continue;
        p.keep = first;
        first = false;
        p.weight = i == j ? int(binom[a[i].s][2]) : a[i].s * a[j].s;
        p.du = a[i].d;
        p.dv = a[j].d;
        p.cu = a[i].c;
        p.cv = a[j].c;
        p.n = 0;
        for (int l = 0; l < int(a.size()); ++l) {
          auto b = a[l];
          b.s -= (l == i) + (l == j);
          if (b.s)
            p.a[p.n++] = b;
        }
        for (p.edge = 0; p.edge <= 1; ++p.edge)
          p.rec(0, 0, 0, 0, Key{}, 0, 1, n - 2);
      }
    assert(!p.plain.empty() && p.moves.size() <= p.plain.size());
    p.moves.resize(p.plain.size());
    cout << n << " " << k << " " << shift << " " << memo.size();
    for (int i = 0; i < int(p.plain.size()); i++) {
      assert(p.moves[i] % 2 == 0);
      cout << " " << fmt(p.plain[i]) << ":" << fmt(p.moves[i] / 2);
    }
    cout << endl;
  }
}
