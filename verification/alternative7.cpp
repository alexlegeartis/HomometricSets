// Independent weight-seven search. Match all single gaps to directed
// arcs that avoid a common omitted source gap, or permute the gaps.
#ifdef NDEBUG
#error Run with assertions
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
using V = array<I, 7>;
V operator+(V a, const V& b) {
  for (int i = 0; i < 7; i++) a[i] += b[i];
  return a;
}
V operator-(V a, const V& b) {
  for (int i = 0; i < 7; i++) a[i] -= b[i];
  return a;
}
V operator*(I s, V a) {
  for (auto& x : a) x *= s;
  return a;
}
I dot(const V& a, const V& b) {
  I s = 0;
  for (int i = 0; i < 7; i++) s += a[i] * b[i];
  return s;
}
V ones = {1, 1, 1, 1, 1, 1, 1};
int supp(const V& a) {
  int m = a[0] > 0;
  for (int i = 1; i < 7; i++)
    if (a[i] > 0) m += 1 << i;
  return m;
}
using Cone = vector<V>;
Cone start() {
  Cone r;
  for (int i = 0; i < 7; i++) {
    V a{};
    a[i] = 1;
    r.push_back(a);
  }
  return r;
}
Cone section(const Cone& r, const V& f) {
  I v[128];
  int mask[128];
  int k = (int)r.size();
  assert(k <= 128);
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
          assert(abs(v[i]) < 100000000 && abs(v[j]) < 100000000);
          V x = v[i] * r[j] - v[j] * r[i];
          I d = 0;
          for (I a : x) d = gcd(d, a);
          for (I& a : x) a /= d;
          live |= m;
          assert(dot(ones, x) < 32768);
          s.push_back(x);
        }
  if (live != 127) s.clear();
  return s;
}
using Gaps = array<V, 7>;
using Rem = array<V, 14>;
using Key = vector<array<I, 14>>;
struct Search {
  set<Key> keys;
  I hits = 0, iter[15] = {}, total = 0, passes = 0;
  int maxden = 0, maxr = 0;
  Gaps h;
  V circ;
  void finish(const Cone& c) {
    Key key;
    for (const V& g : c) {
      array<I, 14> x;
      for (int i = 0; i < 7; i++) x[i] = g[i];
      for (int i = 0; i < 7; i++) x[i + 7] = dot(h[i], g);
      key.push_back(x);
    }
    for (int j = 0; j < 7; j++)
      for (int s : {1, -1}) {
        bool eq = true;
        for (const auto& x : key)
          for (int i = 0; i < 7; i++)
            if (x[7 + i] != x[(7 + j + s * i) % 7]) {
              eq = false;
              break;
            }
        if (eq) return;
      }
    hits++;
    sort(key.begin(), key.end());
    keys.insert(key);
  }
  void solve(const Cone& c, Rem& a, Rem& b, int n) {
    ++iter[n];
    int k = (int)c.size();
    maxr = max(maxr, k);
    if (k == 1) {
      I t = dot(circ, c[0]);
      maxden = max(maxden, (int)t);
      I l[14]{}, r[14]{};
      for (int i = 0; i < n; i++) {
        I x = dot(c[0], a[i]), y = dot(c[0], b[i]);
        l[i] = min(x, t - x);
        r[i] = min(y, t - y);
      }
      sort(l, l + 14);
      sort(r, r + 14);
      if (equal(l, l + 14, r)) finish(c);
      return;
    }
    if (!n) {
      finish(c);
      return;
    }
    // Encode the signs on four extreme rays per word, with a guard bit.
    assert(k <= 32);
    unsigned long long va[14][8], vb[28][8];
    int blocks = (k + 3) / 4;
    for (int u = 0; u < blocks; u++) {
      unsigned long long packed[7] = {};
      for (int z = 0; z < 4 && 4 * u + z < k; z++) {
        const auto& g = c[4 * u + z];
        assert(dot(ones, g) < 32768);
        for (int l = 0; l < 7; l++)
          packed[l] |= (unsigned long long)g[l] << (16 * z);
      }
      unsigned long long t = 0;
      for (auto v : packed) t += v;
      for (int i = 0; i < n; i++) {
        unsigned long long x = 0, y = 0;
        for (int l = 0; l < 7; l++) {
          x += a[i][l] * packed[l];
          y += b[i][l] * packed[l];
        }
        va[i][u] = x;
        vb[2 * i][u] = y;
        vb[2 * i + 1][u] = t - y;
      }
    }
    int best = 30, bi = -1, bj = -1;
    unsigned choices = 0;
    unsigned row[14] = {}, col[14] = {};
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++) {
        for (int s = 0; s < 2; s++) {
          constexpr unsigned long long mark = 0x8000800080008000ULL;
          unsigned long long pos = 0, neg = 0;
          for (int u = 0; u < blocks; u++) {
            auto x = va[i][u], y = vb[2 * j + s][u];
            pos |= ~((y | mark) - x);
            neg |= ~((x | mark) - y);
          }
          pos &= mark;
          neg &= mark;
          if (!pos && !neg) {
            swap(a[i], a[n - 1]);
            swap(b[j], b[n - 1]);
            solve(c, a, b, n - 1);
            swap(a[i], a[n - 1]);
            swap(b[j], b[n - 1]);
            return;
          }
          if (pos && neg) {
            row[i] |= 1u << (2 * j + s);
            col[j] |= 1u << (2 * i + s);
          }
        }
      }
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
      V f = (z & 1) ? a[i] + b[j] - circ : a[i] - b[j];
      Cone d = section(c, f);
      assert(!d.empty());
      swap(a[i], a[n - 1]);
      swap(b[j], b[n - 1]);
      solve(d, a, b, n - 1);
      swap(a[i], a[n - 1]);
      swap(b[j], b[n - 1]);
    }
  }
  void permutations() {
    circ = ones;
    Cone startcone = start();
    Rem a, b;
    array<int, 7> p = {0, 1, 2, 3, 4, 5, 6};
    for (int i = 0; i < 7; i++) {
      a[i] = startcone[i] + startcone[(i + 1) % 7];
      a[7 + i] = a[i] + startcone[(i + 2) % 7];
    }
    do {
      if (p[1] > p[6]) continue;
      for (int i = 0; i < 7; i++) h[i] = startcone[p[i]];
      for (int i = 0; i < 7; i++) b[i] = h[i] + h[(i + 1) % 7];
      for (int i = 0; i < 7; i++) b[7 + i] = b[i] + h[(i + 2) % 7];
      solve(startcone, a, b, 14);
    } while (next_permutation(p.begin() + 1, p.end()));
  }
  void process(const array<V, 21>& arc, int mask) {
    Rem a;
    array<int, 7> pick;
    for (int i = 0, j = 0, k = 0; i < 21; i++) {
      if (mask >> i & 1)
        pick[j++] = i;
      else
        a[k++] = arc[i];
    }
    total++;
    h[0] = arc[pick[0]];
    circ = {};
    for (int u : pick) circ = circ + arc[u];
    // The final source gap does not occur in any selected arc.
    Cone c = section(start(), circ - ones);
    if (c.empty()) return;
    passes++;
    circ = ones;
    do {
      if (pick[1] > pick[6]) continue;
      for (int i = 1; i < 7; i++) h[i] = arc[pick[i]];
      Rem b;
      for (int i = 0; i < 7; i++) b[i] = h[i] + h[(i + 1) % 7];
      for (int i = 0; i < 7; i++) b[7 + i] = b[i] + h[(i + 2) % 7];
      solve(c, a, b, 14);
    } while (next_permutation(pick.begin() + 1, pick.end()));
  }
};
int main() {
  array<V, 21> arc;
  int cur = 0;
  for (int d = 1; d <= 6; d++)
    for (int i = 0; i + d <= 6; i++) {
      V v{};
      for (int z = i; z < i + d; z++) v[z] = 1;
      arc[cur++] = v;
    }
  int rev[21] = {};
  for (int i = 0; i < 21; i++) {
    V v = arc[i];
    reverse(v.begin(), v.begin() + 6);
    rev[i] = find(arc.begin(), arc.end(), v) - arc.begin();
  }
  vector<int> masks;
  for (int m = 0; m < 1 << 21; ++m)
    if (__builtin_popcount(m) == 7 && __builtin_popcount(m & 63) >= 2) {
      int r = 0;
      for (int j = 0; j < 21; j++)
        if (m >> j & 1) r |= 1 << rev[j];
      if (r >= m) masks.push_back(m);
    }
  fprintf(stderr, "%zu masks\n", masks.size());
  assert(masks.size() == 40014);
  set<Key> keys;
  I hits = 0, iters[15] = {}, total = 0, passes = 0;
  int done = 0, md = 0, mr = 0;
  double tic = omp_get_wtime();
#pragma omp parallel
  {
    Search search;
#pragma omp for schedule(dynamic)
    for (int t = 0; t < (int)masks.size(); t++) {
      if (t == 0) search.permutations();
      search.process(arc, masks[t]);
      int d;
#pragma omp atomic capture
      d = ++done;
      if (d % 500 == 0)
        fprintf(stderr, "done %d, %.2f sec\n", d, omp_get_wtime() - tic);
    }
#pragma omp critical
    {
      keys.insert(search.keys.begin(), search.keys.end());
      hits += search.hits;
      for (int i = 0; i < 15; i++) iters[i] += search.iter[i];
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
  for (int i = 14; i >= 0; i--) fprintf(stderr, "%d %lld\n", i, iters[i]);
  assert(hits == 1787412 && keys.size() == 134410);
  for (const Key& key : keys) {
    for (const auto& x : key)
      for (I a : x) cout << a << ' ';
    cout << '\n';
  }
}
