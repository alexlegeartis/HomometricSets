#include <cassert>
#include <cstdint>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
#include <algorithm>
#include <array>
#include <numeric>
#include <vector>
using namespace std;
constexpr int K = NOTES;
#ifndef PRIME
#define PRIME 7
#endif
constexpr int p = PRIME;
static_assert(p == 7 || p == 5);
constexpr int bound = p * p * p * p * p * p * p;
using V = array<int, K>;
static vector<int> buckets[2 * bound], fallback, seen;
static int stamp = 0;
// Emit all projective points of the row span modulo p when rank is preserved.
// Rank loss triggers a conservative fallback to direct tests.
template <class F> bool points(const int64_t *X, int b, int dim, F put) {
  V w[K] = {};
  int rank = 0;
  for (int i = 0; i < b; i++) {
    V v{};
    for (int j = 0; j < K; j++)
      v[j] = X[i * K + j] % p;
    for (int j = 0; j < K; j++)
      if (v[j]) {
        int a = v[j];
        if (w[j][j]) {
          for (int k = j; k < K; k++)
            v[k] = (v[k] + p * p - a * w[j][k]) % p;
        } else {
          int inv = 1;
          while (inv * a % p != 1)
            ++inv;
          for (int k = j; k < K; k++)
            w[j][k] = v[k] * inv % p;
          ++rank;
          break;
        }
      }
  }
  if (rank != dim)
    return false;
  auto rec = [&](auto &&self, int j, bool used, V v) -> void {
    if (j == K) {
      if (used) {
        int h = 0;
        for (int a : v)
          h = p * h + a;
        assert(h >= 0 && h < 2 * bound);
        put(h);
      }
      return;
    }
    int count = w[j][j] ? (used ? p : 2) : 1;
    for (int a = 0; a < count; a++) {
      self(self, j + 1, used || a, v);
      if (a + 1 < count)
        for (int k = j; k < K; k++)
          v[k] = (v[k] + w[j][k]) % p;
    }
  };
  rec(rec, 0, false, V{});
  return true;
}
extern "C" void reset_index(int m) {
  for (auto &u : buckets)
    u.clear();
  fallback.clear();
  seen.assign(m, 0);
  stamp = 0;
}
extern "C" void register_space(int j, int b, int d, const int64_t *X) {
  if (!points(X, b, d, [&](int h) { buckets[h].push_back(j); }))
    fallback.push_back(j);
}
#include <cassert>
#include <cstdint>
// Return all inclusions and candidates for positive intersections.
// Intersections of a two-ray cone with another span use the ratio test.
using I = int64_t;
I dot(const I *a, const I *b) {
  I v = 0;
  for (int i = 0; i < K; i++)
    v += a[i] * b[i];
  return v;
}
extern "C" int screen(int m, int b, const I *X, const I *table, int *result,
                      int check_intersections, int dim) {
  vector<int> ids;
  ++stamp;
  if (dim && points(X, b, dim, [&](int h) {
        for (int j : buckets[h])
          if (seen[j] != stamp) {
            seen[j] = stamp;
            ids.push_back(j);
          }
      }))
    ids.insert(ids.end(), fallback.begin(), fallback.end());
  else {
    ids.resize(m);
    iota(ids.begin(), ids.end(), 0);
  }
  int count = 0;
  for (int j : ids) {
    const I *base = table + (1+K*(K-1)) * j;
    bool ok = true, subset = true;
    I v0 = 0, v1 = 0;
    for (int k = 0; k < base[0]; k++) {
      const I *f = base + 1 + K * k;
      I a = dot(f, X);
      if (!check_intersections && a) {
        ok = false;
        break;
      }
      if (b == 2) {
        I h = dot(f, X + K);
        if (!a && !h)
          continue;
        if (!check_intersections || !a || !h || ((a > 0) == (h > 0)) ||
            ((v0 || v1) && a * v1 != h * v0)) {
          ok = false;
          break;
        }
        subset = false;
        v0 = a;
        v1 = h;
      } else {
        bool p = a > 0, q = a < 0;
        for (int i = 1; i < b; i++) {
          I s = dot(f, X + K * i);
          p |= (s > 0);
          q |= (s < 0);
        }
        if (!(p || q))
          continue;
        if (!check_intersections || p != q) {
          ok = false;
          break;
        }
        subset = false;
      }
    }
    if (ok)
      result[count++] = subset ? j : ~j;
  }
  return count;
}
