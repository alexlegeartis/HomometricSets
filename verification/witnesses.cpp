#include <bits/stdc++.h>
using namespace std;
constexpr int K = NOTES;
#ifdef NDEBUG
#error Enable assertions
#endif
using V = array<int, 5>;
using S = array<int, K>;
using Edge = pair<S, S>;
int mod(int a, int n) {
  a %= n;
  return a < 0 ? a + n : a;
}
int eval(const V &a, const V &b, int n) {
  int z = 0;
  for (int i = 0; i < 5; i++)
    z += a[i] * b[i];
  return mod(z, n);
}
S canon(S A, int n) {
  S B = A;
  for (int x : A)
    for (int s : {1, -1}) {
      S C = A;
      for (int &y : C)
        y = mod(s * (y - x), n);
      sort(C.begin(), C.end());
      B = min(B, C);
    }
  return B;
}
struct Record {
  int id, r, d;
  V pts[2][K]{};
  vector<V> group[5];
  void read() {
    cin >> id >> r >> d;
    assert(r >= 0 && r <= 4 && d > 0 && d <= 126);
    for (auto &side : pts)
      for (auto &pt : side)
        for (int i = 0; i <= r; i++) {
          cin >> pt[i];
          assert(abs(pt[i]) < 200);
        }
    for (int i = 0; i < K; i++)
      for (int j = 0; j < K; j++)
        if (i != j) {
          V v{};
          for (int k = 0; k <= r; k++)
            v[k] = pts[0][i][k] - pts[0][j][k];
          v[r] = mod(v[r], d);
          int last = r;
          while (last > 0 && !v[last - 1])
            --last;
          group[last].push_back(v);
        }
    for (int i = 0; i < r; i++) {
      V unit{};
      unit[i] = 1;
      assert(count(group[i + 1].begin(), group[i + 1].end(), unit));
    }
  }
  Edge image(int n, const V &x) const {
    S z[2];
    for (int i = 0; i < 2; i++) {
      for (int j = 0; j < K; j++)
        z[i][j] = eval(pts[i][j], x, n);
      z[i] = canon(z[i], n);
    }
    if (z[0] > z[1])
      swap(z[0], z[1]);
    return {z[0], z[1]};
  }
};
struct Query {
  int n;
  Edge target;
  vector<int> left, opts;
  bool dfs(const Record &F, int j, V &x) {
    assert(0 <= j && j <= F.r && j <= 4);
    int log[K*(K-1)], z = 0;
    bool ok = true;
    for (auto &v : F.group[j]) {
      int h = eval(v, x, n);
      if (!left[h]) {
        ok = false;
        break;
      }
      left[h]--;
      log[z++] = h;
    }
    bool hit = false;
    if (ok) {
      if (j == F.r)
        hit = (F.image(n, x) == target);
      else
        for (int a : opts)
          if (left[a]) {
            x[j] = a;
            if (dfs(F, j + 1, x)) {
              hit = true;
              break;
            }
          }
    }
    while (z)
      left[log[--z]]++;
    return hit;
  }
  bool matches(const Record &F) {
    if (n % F.d)
      return false;
    for (int u = 1; u <= F.d; u++)
      if (gcd(u, F.d) == 1) {
        V x{};
        x[F.r] = u * (n / F.d) % n;
        if (dfs(F, 0, x))
          return true;
      }
    return false;
  }
  bool test(const vector<Record> &all, int i, V x) {
    const Record &F = all[i];
    assert(n >= K && n < 150000 && n / gcd(n, x[F.r]) == F.d);
    for (int a : x)
      assert(a >= 0 && a < n);
    target = F.image(n, x);
    auto [A, B] = target;
    if (A == B || set<int>(A.begin(), A.end()).size() != K ||
        set<int>(B.begin(), B.end()).size() != K)
      return false;
    left.assign(n, 0);
    opts.clear();
    for (int a : A)
      for (int b : A)
        if (a != b) {
          int h = mod(a - b, n);
          if (!left[h]++)
            opts.push_back(h);
        }
    auto copy = left;
    for (int a : B)
      for (int b : B)
        if (a != b)
          assert(--copy[mod(a - b, n)] >= 0);
    assert(matches(F));
    for (auto &H : all)
      if (H.id != F.id && matches(H))
        return false;
    return true;
  }
};
int main() {
  int m;
  cin >> m;
  assert(m == (K==6 ? 37 : K==7 ? 265 : 1637));
  vector<Record> forms(m);
  for (int i = 0; i < m; i++) {
    forms[i].read();
    assert(forms[i].id == i + 1);
  }
  int cases;
  cin >> cases;
  assert(cin && cases == m);
  vector<string> result(m);
  vector<vector<pair<int, V>>> tries(m);
  for (int i = 0; i < m; ++i) {
    int id, count;
    cin >> id >> count;
    assert(id == i + 1 && count > 0);
    while (count--) {
      int n;
      V x{};
      cin >> n;
      for (int j = 0; j <= forms[i].r; j++)
        cin >> x[j];
      assert(cin);
      tries[i].push_back({n, x});
    }
  }
#pragma omp parallel for schedule(dynamic)
  for (int i = 0; i < m; i++) {
    Query q;
    for (auto [n, x] : tries[i]) {
      q.n = n;
      if (q.test(forms, i, x)) {
        ostringstream out;
        out << i + 1 << " " << n;
        for (int k = 0; k <= forms[i].r; k++)
          out << " " << x[k];
        result[i] = out.str();
        break;
      }
    }
    if (result[i].empty())
      fprintf(stderr, "unresolved %d\n", i + 1);
  }
  for (auto &s : result) {
    assert(!s.empty());
    cout << s << "\n";
  }
}
