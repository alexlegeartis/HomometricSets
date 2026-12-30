// Stage 1. Enumerate the graphs of possible homometric pairs in gap
// coordinates. No n is fixed. Compile with assertions and overflow trapping
// (see Makefile).
#ifdef NDEBUG
#error Run with assertions enabled
#endif
#include <omp.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>
using namespace std;

using I = long long;
using V = array<I, 6>;
V operator+(V a, const V& b) {
  for (int i = 0; i < 6; i++) a[i] += b[i];
  return a;
}
V operator-(V a, const V& b) {
  for (int i = 0; i < 6; i++) a[i] -= b[i];
  return a;
}
V operator*(I s, V a) {
  for (auto& x : a) x *= s;
  return a;
}
I dot(const V& a, const V& b) {
  I s = 0;
  for (int i = 0; i < 6; i++) s += a[i] * b[i];
  return s;
}
V ones = {1, 1, 1, 1, 1, 1};
int supp(const V& a) {
  int m = a[0] > 0;
  for (int i = 1; i < 6; i++)
    if (a[i] > 0) m += 1 << i;
  return m;
}
using Cone = vector<V>;
Cone start() {
  Cone r;
  for (int i = 0; i < 6; i++) {
    V a{};
    a[i] = 1;
    r.push_back(a);
  }
  return r;
}
// Intersect the nonnegative part of a linear space with f = 0.
// An opposite pair of old rays gives a new ray precisely when its
// combined support contains no other old ray. See the face lemma.
Cone section(const Cone& r, const V& f) {
  I v[64];
  int mask[64];
  int k = (int)r.size();
  assert(k <= 64);
  int live = 0;
  for (int i = 0; i < k; i++) {
    mask[i] = supp(r[i]);
    v[i] = dot(f, r[i]);
  }
  Cone s;
  s.reserve(8);
  for (int i = 0; i < k; i++)
    if (v[i] == 0) {
      s.push_back(r[i]);
      live |= mask[i];
    }
  for (int i = 0; i < k; i++)
    if (v[i] > 0)
      for (int j = 0; j < k; j++)
        if (v[j] < 0) {
          int m = mask[i] | mask[j];
          bool keep = true;
          for (int l = 0; l < k; l++)
            if (l != i && l != j && (mask[l] & ~m) == 0) {
              keep = false;
              break;
            }
          if (!keep) continue;
          V x = v[i] * r[j] - v[j] * r[i];
          I d = 0;
          for (I a : x) d = gcd(d, a);
          for (I& a : x) a /= d;
          live |= m;
          s.push_back(x);
        }
  if (live != 63) s.clear();
  return s;
}
using Gaps = array<V, 6>;
using Rem = array<V, 9>;
using Key = vector<array<I, 12>>;
struct Search {
  set<Key> keys;
  I hits = 0, iter[11] = {}, total = 0, passes = 0;
  int maxden = 0, maxr = 0;
  Gaps h;
  // One row of the graph is (r, h(r)). Discard maps identically
  // dihedral to the source. A map may still be trivial at special inputs.
  void finish(const Cone& c) {
    Key key;
    for (const V& g : c) {
      array<I, 12> x;
      for (int i = 0; i < 6; i++) {
        x[i] = g[i];
        x[i + 6] = dot(h[i], g);
      }
      key.push_back(x);
    }
    for (int j = 0; j < 6; j++)
      for (int s : {1, -1}) {
        bool eq = true;
        for (const auto& x : key)
          for (int i = 0; i < 6; i++)
            if (x[6 + i] != x[(6 + j + s * i) % 6]) {
              eq = false;
              break;
            }
        if (eq) return;
      }
    hits++;
    sort(key.begin(), key.end());
    keys.insert(key);
  }
  // Match the remaining arcs. Both signs of each comparison are
  // necessary because either arc between two endpoints may be shorter.
  void solve(const Cone& c, Rem a, Rem b, int n) {
    assert(0 <= n && n <= 9);
    ++iter[n];
    int k = (int)c.size();
    maxr = max(maxr, k);
    // The entire ray has constant distance ratios.
    if (k == 1) {
      I t = dot(ones, c[0]);
      maxden = max(maxden, (int)t);
      array<I, 9> l{}, r{};
      for (int i = 0; i < n; i++) {
        I x = dot(c[0], a[i]), y = dot(c[0], b[i]);
        l[i] = min(x, t - x);
        r[i] = min(y, t - y);
      }
      sort(l.begin(), l.end());
      sort(r.begin(), r.end());
      if (l == r) finish(c);
      return;
    }
    if (!n) {
      finish(c);
      return;
    }
    int best = 20, bi = -1, bj = -1;
    unsigned choices = 0;
    unsigned row[9] = {}, col[9] = {};
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++) {
        for (int s = 0; s < 2; s++) {
          V f = s ? a[i] + b[j] - ones : a[i] - b[j];
          int flags = 0;
          for (const V& x : c) {
            I v = dot(x, f);
            flags |= (v > 0 ? 1 : v < 0 ? 2 : 0);
          }
          // Cancel an identically common class. Otherwise both strict
          // signs must occur to meet the positive part of the cone.
          if (!(flags & 3)) {
            a[i] = a[n - 1];
            b[j] = b[n - 1];
            solve(c, a, b, n - 1);
            return;
          }
          if (flags == 3) {
            row[i] |= 1u << (2 * j + s);
            col[j] |= 1u << (2 * i + s);
          }
        }
      }
    // Branch on an arc with the fewest feasible matches.
    for (int i = 0; i < n; i++) {
      if (!row[i] || !col[i]) return;
      int u = __builtin_popcount(row[i]), v = __builtin_popcount(col[i]);
      if (u <= best) {
        bi = i;
        bj = -1;
        choices = row[i];
        best = u;
      }
      if (v <= best) {
        bi = -1;
        bj = i;
        choices = col[i];
        best = v;
      }
    }
    while (choices) {
      int z = __builtin_ctz(choices);
      choices &= choices - 1;
      int i = bi < 0 ? z / 2 : bi, j = bj < 0 ? z / 2 : bj;
      V f = (z & 1) ? a[i] + b[j] - ones : a[i] - b[j];
      Cone d = section(c, f);
      assert(!d.empty());
      swap(a[i], a[n - 1]);
      swap(b[j], b[n - 1]);
      solve(d, a, b, n - 1);
      swap(a[i], a[n - 1]);
      swap(b[j], b[n - 1]);
    }
  }
  // Set h[0] = g[0]. A display of each pair in this form exists
  // because the shortest distance is a gap on each side.
  void process(const array<V, 15>& arc, int mask) {
    Rem a;
    array<int, 5> pick;
    for (int i = 1, j = 0, k = 0; i < 15; i++) {
      if (mask >> i & 1)
        pick[j++] = i;
      else
        a[k++] = arc[i];
    }
    h[0] = arc[0];
    for (int bits = 0; bits < 32; bits++) {
      array<V, 5> t;
      V f = h[0] - ones;
      for (int i = 0; i < 5; i++) {
        t[i] = arc[pick[i]];
        if (bits >> i & 1) t[i] = ones - t[i];
        f = f + t[i];
      }
      total++;
      Cone c = section(start(), f);
      if (c.empty()) continue;
      passes++;
      array<int, 5> order = {0, 1, 2, 3, 4};
      do {
        // Reversing the other five labels gives the reflected target.
        if (order[0] > order[4]) continue;
        for (int i = 1; i < 6; i++) h[i] = t[order[i - 1]];
        // Six length-two arcs and three length-three arcs in h.
        Rem b;
        for (int i = 0; i < 6; i++) b[i] = h[i] + h[(i + 1) % 6];
        for (int i = 0; i < 3; i++) b[6 + i] = b[i] + h[i + 2];
        solve(c, a, b, 9);
      } while (next_permutation(order.begin(), order.end()));
    }
  }
};
int main() {
  array<V, 15> arc;
  int cur = 0;
  for (int i = 0; i < 6; i++)
    for (int j = i + 1; j < 6; j++) {
      V v{};
      for (int z = i; z < j; z++) v[z] = 1;
      arc[cur++] = v;
    }
  vector<int> masks;
  for (int m = 0; m < 32768; m += 2)
    if (__builtin_popcount(m) == 5) masks.push_back(m);
  set<Key> keys;
  I hits = 0, iters[10] = {}, total = 0, passes = 0;
  int done = 0, md = 0, mr = 0;
  double tic = omp_get_wtime();
  assert(masks.size() == 2002);
#pragma omp parallel
  {
    Search search;
#pragma omp for schedule(dynamic)
    for (int t = 0; t < (int)masks.size(); t++) {
      search.process(arc, masks[t]);
      int d;
#pragma omp atomic capture
      d = ++done;
      if (d % 250 == 0)
        fprintf(stderr, "done %d, %.2f sec\n", d, omp_get_wtime() - tic);
    }
#pragma omp critical
    {
      keys.insert(search.keys.begin(), search.keys.end());
      hits += search.hits;
      for (int i = 0; i < 10; i++) iters[i] += search.iter[i];
      md = max(md, search.maxden);
      mr = max(mr, search.maxr);
      total += search.total;
      passes += search.passes;
    }
  }
  fprintf(
      stderr,
      "tested %lld, passed %lld, hits %lld, cones %zu, maxden %d, maxr %d\n",
      total, passes, hits, keys.size(), md, mr);
  for (int i = 9; i >= 0; i--) fprintf(stderr, "%d %lld\n", i, iters[i]);
  assert(total == 64064 && passes == 9484 && iters[9] == 569040);
  assert(hits == 110568 && keys.size() == 23464);
  for (const Key& key : keys) {
    for (const auto& x : key)
      for (I a : x) cout << a << ' ';
    cout << '\n';
  }
}
