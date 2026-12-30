#include <omp.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
// Pair search. See Section 6 for the invariants of the two multisets.
// Each partial word stores linear forms in its originally matched gaps.
using namespace std;
#ifndef NOTES
#define NOTES 8
#endif
constexpr int K = NOTES;
constexpr int L = K * (K - 2);
using I = int64_t;
using V = array<int, K>;
using Mask = __uint128_t;
inline V operator+(V a, const V& b) {
  for (int i = 0; i < K; i++) a[i] += b[i];
  return a;
}
inline V operator-(V a, const V& b) {
  for (int i = 0; i < K; i++) a[i] -= b[i];
  return a;
}
inline I dot(const V& a, const V& b) {
  I t = 0;
  for (int i = 0; i < K; i++) t += I(a[i]) * b[i];
  return t;
}
const V zero{};
struct Ray {
  V x;
  Mask supp;
};
struct Cone {
  vector<Ray> v;
  int next = 0;
  int signs(const V& f) const {
    int t = 0;
    for (const auto& r : v) {
      I a = dot(f, r.x);
      t |= a > 0 ? 1 : a < 0 ? 2 : 4;
    }
    return t;
  }
};
using Key = vector<array<int, 2 * K>>;
struct Side {
  V g[K]{};
  V total{};
  int free = K, n = 0, common = 0;
  V a[L];
  void put(int i, const V& x) {
    assert(g[i] == zero && x != zero);
    g[i] = x;
    free--;
    total = total + x;
    V part = x;
    for (int u = 0; u < K - 1; u++) {
      if (u) {
        auto& r = g[(i + K - u) % K];
        if (r == zero) break;
        part = part + r;
      }
      V h = part;
      for (int t = 0; t + u < K - 1; t++) {
        if (t) {
          auto& r = g[(i + t) % K];
          if (r == zero) break;
          h = h + r;
        }
        if (t + u) {
          assert(n < L);
          a[n++] = h;
        }
      }
    }
  }
  void erase(int i) { swap(a[i], a[--n]); }
  void undo(int i) {
    swap(a[i], a[n]);
    ++n;
  }
};
struct Search {
  set<Key> keys;
  int shared;
  long long nodes = 0, hits = 0, split = 0;
  int peak = 0, bits = 0, peakx = 0;
  Cone cut(const Cone& c, const V& f, bool equality) {
    // Intersect with f=0 or f>=0. Additional bits record positive slacks.
    Cone d;
    int n = c.v.size();
    I vals[512];
    assert(n <= 512);
    assert(c.next < 128);
    d.next = c.next + !equality;
    Mask bit = Mask(1) << c.next, live = 0;
    d.v.reserve(n + 2);
    for (int i = 0; i < n; ++i) {
      auto r = c.v[i];
      I a = dot(r.x, f);
      vals[i] = a;
      if (!a || (!equality && a > 0)) {
        if (a > 0) r.supp |= bit;
        d.v.push_back(r);
        live |= r.supp;
      }
    }
    for (int i = 0; i < n; ++i)
      if (vals[i] > 0)
        for (int j = 0; j < n; ++j)
          if (vals[j] < 0) {
            Mask m = c.v[i].supp | c.v[j].supp;
            bool adj = true;
            for (int k = 0; k < n; ++k)
              if (k != i && k != j && (c.v[k].supp & ~m) == 0) {
                adj = false;
                break;
              }
            if (!adj) continue;
            array<I, K> u{};
            I g = 0;
            for (int k = 0; k < shared; k++) {
              u[k] = vals[i] * c.v[j].x[k] - vals[j] * c.v[i].x[k];
              g = gcd(g, u[k]);
            }
            assert(g > 0);
            V x{};
            for (int k = 0; k < shared; k++) {
              I z = u[k] / g;
              assert(0 <= z && z < 1000000);
              x[k] = int(z);
              peakx = max(peakx, x[k]);
            }
            live |= m;
            d.v.push_back({x, m});
          }
    Mask required = (Mask(1) << shared) - 1;
    if ((live & required) != required) d.v.clear();
    return d;
  }
  void finish(const Cone& c, const Side& A, const Side& B) {
    Key w;
    for (auto& r : c.v) {
      array<int, 2 * K> row{};
      for (int i = 0; i < K; i++) {
        I x = dot(A.g[i], r.x), y = dot(B.g[i], r.x);
        assert(0 <= x && x < 1000000000 && 0 <= y && y < 1000000000);
        row[i] = x;
        row[i + K] = y;
      }
      w.push_back(row);
    }
    for (int j = 0; j < K; j++)
      for (int s : {1, -1}) {
        bool eq = true;
        for (auto& row : w)
          for (int i = 0; i < K; i++)
            if (row[i] != row[K + (K + j + s * i) % K]) {
              eq = false;
              break;
            }
        if (eq) return;
      }
    hits++;
    sort(w.begin(), w.end());
    keys.insert(w);
  }
  // All gaps are filled. Test equality of the remaining directed arcs.
  // Entries have at most 15 bits. Each machine word contains 4 lanes,
  // with the high bit reserved for borrow-free strict comparisons.
  using J = uint64_t;

  template <int P>
  void match(const Cone& c, Side& A, Side& B) {
    const int n = A.n;
    assert(n == B.n && n <= L && int(c.v.size()) <= P * 4);
    J X[L][P] = {}, Y[L][P] = {};
    for (int u = 0; u < (int)c.v.size(); u++) {
      const V& x = c.v[u].x;
      int shift = 16 * (u % 4);
      for (int i = 0; i < n; ++i) {
        I a = dot(A.a[i], x), b = dot(B.a[i], x);
        assert(a >= 0 && a < 32768 && b >= 0 && b < 32768);
        X[i][u / 4] |= J(a) << shift;
        Y[i][u / 4] |= J(b) << shift;
      }
    }
    // Cancel common forms, including after restriction to a subspace.
    J U = (1ULL << n) - 1, W = U;
    for (int i = 0; i < n; i++) {
      J s = W;
      while (s) {
        int j = __builtin_ctzll(s);
        s &= s - 1;
        if (X[i][0] != Y[j][0]) continue;
        bool eq = true;
        for (int u = 1; u < P; u++)
          if (X[i][u] != Y[j][u]) {
            eq = false;
            break;
          }
        if (eq) {
          U ^= 1ULL << i;
          W ^= 1ULL << j;
          break;
        }
      }
    }
    if (!U) {
      finish(c, A, B);
      return;
    }
    if (c.v.size() == 1) return;
    const J guard = 0x8000800080008000ULL;
    J col[L] = {}, opts = 0;
    int bi = -1, bj = -1, best = 100;
    for (J h = U; h; h &= h - 1) {
      int i = __builtin_ctzll(h);
      J row = 0;
      for (J l = W; l; l &= l - 1) {
        int j = __builtin_ctzll(l);
        J lt = 0, gt = 0;
        for (int u = 0; u < P; u++) {
          J a = X[i][u], b = Y[j][u];
          lt |= ~((a | guard) - b);
          gt |= ~((b | guard) - a);
        }
        if ((lt & guard) && (gt & guard)) {
          row |= J(1) << j;
          col[j] |= J(1) << i;
        }
      }
      if (!row) return;
      int r = __builtin_popcountll(row);
      if (r < best) {
        bi = i;
        best = r;
        opts = row;
      }
    }
    for (J l = W; l; l &= l - 1) {
      int j = __builtin_ctzll(l);
      if (!col[j]) return;
      int r = __builtin_popcountll(col[j]);
      if (r < best) {
        bj = j;
        bi = -1;
        best = r;
        opts = col[j];
      }
    }
    while (opts) {
      int z = __builtin_ctzll(opts);
      opts &= opts - 1;
      int i = bi < 0 ? z : bi, j = bj < 0 ? z : bj;
      Cone d = cut(c, A.a[i] - B.a[j], true);
      complete(d, A, B);
    }
  }
  void complete(const Cone& c, Side& A, Side& B) {
    int b = c.v.size();
    if (b <= 4)
      match<1>(c, A, B);
    else if (b <= 8)
      match<2>(c, A, B);
    else if (b <= 16)
      match<4>(c, A, B);
    else if (b <= 32)
      match<8>(c, A, B);
    else
      match<32>(c, A, B);
  }
  void last(const Cone& c, Side& U, Side& W) {
    V f = U.total - W.total;
    int t = c.signs(f);
    if (!(t & 1)) return;
    if (t & 2) {
      last(cut(c, f, false), U, W);
      return;
    }
    int i = 0;
    while (W.g[i] != zero) i++;
    int old = W.n;
    assert(W.n < L);
    W.a[W.n++] = f;
    W.put(i, f);
    complete(c, U, W);
    W.n = old;
    W.total = W.total - f;
    W.free++;
    W.g[i] = zero;
  }
  void solve(const Cone& c, Side& A, Side& B) {
    ++nodes;
    peak = max(peak, (int)c.v.size());
    bits = max(bits, c.next);
    assert(!c.v.empty());
    if (!A.free && !B.free) {
      V f = A.total - B.total;
      int t = c.signs(f);
      if (t == 4)
        complete(c, A, B);
      else if ((t & 3) == 3) {
        Cone d = cut(c, f, true);
        if (!d.v.empty()) complete(d, A, B);
      }
      return;
    }
    if (!A.free && B.free == 1) {
      last(c, A, B);
      return;
    }
    if (!B.free && A.free == 1) {
      last(c, B, A);
      return;
    }
    if (!A.n && !B.n) return;
    // Find a minimum pending arc. If it is not minimal everywhere,
    // split the relative interior into the two strict sides and the
    // equality section. Each call receives the closure of the new cell.
    V z{};
    for (auto& r : c.v) z = z + r.x;
    int loc = -1;
    I best = INT64_MAX;
    bool flip = false;
    for (int i = 0; i < A.n; i++) {
      I x = dot(A.a[i], z);
      if (x < best) {
        loc = i;
        best = x;
      }
    }
    for (int j = 0; j < B.n; j++) {
      I x = dot(B.a[j], z);
      if (x < best) {
        loc = j;
        best = x;
        flip = true;
      }
    }
    Side &U = flip ? B : A, &W = flip ? A : B;
    V x = U.a[loc];
    for (int i = 0; i < W.n; i++)
      if (c.signs(x - W.a[i]) == 4) {
        V y = W.a[i];
        U.erase(loc);
        W.erase(i);
        solve(c, A, B);
        W.a[W.n] = y;
        W.undo(i);
        U.a[U.n] = x;
        U.undo(loc);
        return;
      }
    for (Side* S : {&U, &W})
      for (int i = 0; i < S->n; i++) {
        V f = x - S->a[i];
        if (c.signs(f) & 1) {
          assert((c.signs(f) & 3) == 3);
          ++split;
          solve(cut(c, f, true), A, B);
          solve(cut(c, f, false), A, B);
          solve(cut(c, zero - f, false), A, B);
          return;
        }
      }
    if (!U.free) {
      V f = U.total - W.total;
      for (int i = 0; i < W.free; i++) f = f - x;
      int t = c.signs(f);
      if (!(t & 1) && t != 4) return;
    }
    if (W.free == 1) {
      V f = W.total - U.total;
      for (int i = 1; i < U.free; i++) f = f - x;
      if (!(c.signs(f) & 1)) return;
    }
    U.erase(loc);
    if (W.free) {
      auto old = W.n;
      for (int i = 0; i < K; ++i)
        if (W.g[i] == zero) {
          bool ok = true;
          for (int j = i + 1; j < K; j++)
            if (W.g[j] != zero && !(W.common >> j & 1) &&
                c.signs(W.g[j] - x) == 4) {
              ok = false;
              break;
            }
          if (!ok) continue;
          W.put(i, x);
          solve(c, A, B);
          W.g[i] = zero;
          W.free++;
          W.n = old;
          W.total = W.total - x;
        }
    }
    U.a[U.n] = x;
    U.undo(loc);
  }
  void run(int k, const string& a, const string& b) {
    shared = k;
    Side A, B;
    Cone c;
    c.next = k;
    for (int i = 0; i < k; i++) {
      V z{};
      z[i] = 1;
      c.v.push_back({z, Mask(1) << i});
    }
    for (int i = 0; i < K; i++) {
      if (a[i] != '0') A.put(i, c.v[a[i] - '1'].x);
      if (b[i] != '0') B.put(i, c.v[b[i] - '1'].x);
    }
    for (int i = 0; i < K; i++) {
      if (A.g[i] != zero) A.common |= 1 << i;
      if (B.g[i] != zero) B.common |= 1 << i;
    }
    solve(c, A, B);
  }
};
int main() {
  vector<pair<string, string>> pats[K + 1];
  int k;
  string a, b;
  while (cin >> k >> a >> b) {
    assert(k >= 2 && k <= K && a.size() == K && b.size() == K);
    for (auto s : {a, b}) {
      string u = s;
      sort(u.begin(), u.end());
      assert(u == string(K - k, '0') + string("12345678").substr(0, k));
    }
    pats[k].push_back({a, b});
  }
  set<Key> all;
  double start = omp_get_wtime();
  for (int d = 2; d <= K; d++) {
    long long n = 0, s = 0, h = 0;
    int m = 0, g = 0, p = 0;
    if (pats[d].empty()) continue;
#pragma omp parallel
    {
      Search T;
#pragma omp for schedule(dynamic)
      for (size_t j = 0; j < pats[d].size(); j++)
        T.run(d, pats[d][j].first, pats[d][j].second);
#pragma omp critical
      {
        all.insert(T.keys.begin(), T.keys.end());
        n += T.nodes;
        s += T.split;
        h += T.hits;
        m = max(m, T.peak);
        g = max(g, T.bits);
        p = max(p, T.peakx);
      }
    }
    fprintf(stderr,
            "shared=%d cases=%zu calls=%lld split=%lld hits=%lld keys=%zu "
            "peak=%d mask=%d maxcoord=%d elapsed %.3fs\n",
            d, pats[d].size(), n, s, h, all.size(), m, g, p,
            omp_get_wtime() - start);
  }
  for (auto& w : all) {
    for (auto& r : w)
      for (auto x : r) cout << x << " ";
    cout << "\n";
  }
}
