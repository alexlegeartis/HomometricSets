#include <bits/stdc++.h>
#ifdef NDEBUG
#error Run with assertions enabled
#endif
using namespace std;
using Key = __uint128_t;
// Independent check at fixed n. Enumerate cyclic gap words directly and
// compute the signature from cyclic shifts of a pitch bit mask.
struct Direct {
  int k, n, g[10];
  vector<Key> sig;
  int64_t total = 0;
  void gen(int i, int r, Key points) {
    if (i < k - 1) {
      for (int a = i ? g[0] : 1, m = i ? r - (k - i - 1) * g[0] : r / k; a <= m;
           a++) {
        g[i] = a;
        gen(i + 1, r - a, points | (Key(1) << (n - r + a)));
      }
      return;
    }
    g[i] = r;
    int stab = 0;
    for (int m = 0; m < k; m++)
      if (g[m] == g[0])
        for (int j : {-1, 1}) {
          int u = m, z = 1;
          for (; z < k; z++) {
            u += j;
            if (u == k) u = 0;
            if (u < 0) u = k - 1;
            if (g[u] < g[z]) return;
            if (g[u] > g[z]) break;
          }
          if (z == k) ++stab;
        }
    assert(stab && 2 * n % stab == 0);
    total += 2 * n / stab;
    Key value = 0;
    for (int d = 1; d <= n / 2; d++) {
      Key z=points & ((points >> d) | (points << (n - d)));
      unsigned x=__builtin_popcountll(uint64_t(z))+__builtin_popcountll(uint64_t(z>>64));
      if (2 * d == n) x >>= 1;
      int width = n==71?3:4;
      assert(x < (1u<<width) && width*(n/2)<=128);
      value = (value << width) + x;
    }
    sig.push_back(value);
  }
  string run(int nn, int kk) {
    n = nn;
    k = kk;
    assert(k <= 9 && (n <= 64 || n==71));
    int64_t cn = 1;
    for (int i = 1; i <= k; i++) cn = cn * (n - i + 1) / i;
    sig.reserve(cn / (2 * n) + 20000);
    gen(0, n, 1);
    assert(cn == total);
    sort(sig.begin(), sig.end());
    map<int, int> h;
    for (size_t i = 0, j; i < sig.size(); i = j) {
      for (j = i + 1; j < sig.size() && sig[j] == sig[i]; j++) {
      }
      h[j - i]++;
    }
    ostringstream out;
    out << k << " " << n << " " << sig.size();
    for (auto [m, v] : h) out << " " << m << "=" << v;
    return out.str();
  }
};
int main() {
  vector<pair<int, int>> tests;
  for (int k : {6, 7, 8, 9}) {
    for (int n = k; n <= (k==9 ? 42 : 64); n++) tests.emplace_back(n, k);
    if (k < 9) tests.emplace_back(71, k);
  }
  vector<string> rows(tests.size());
#pragma omp parallel for schedule(dynamic)
  for (size_t i = 0; i < tests.size(); i++) {
    auto [n, k] = tests[i];
    Direct v;
    rows[i] = v.run(n, k);
  }
  for (auto& r : rows) cout << r << "\n";
}
