// Deduplication of linear graphs of homometric bracelet pairs.
// An M is a list of rows, each consisting of K source coordinates and
// K image coordinates. For a source alone, the last K entries are zero.
#include <bits/stdc++.h>
#include <omp.h>
#ifdef NDEBUG
#error Run with assertions
#endif
using namespace std;
#ifndef NOTES
#define NOTES 8
#endif
constexpr int K = NOTES;
#ifndef PRIME
#define PRIME 11
#endif
constexpr int P = PRIME;
static_assert(P == 7 || P == 11 || P == 13 || P == 17);
using R = array<int, 2 * K>;
using M = vector<R>;
using i64 = long long;
constexpr int lim = 100000000;
int perm[2 * K][K];
void init() {
  for (int a = 0; a < 2 * K; a++)
    for (int j = 0; j < K; j++)
      perm[a][j] = (K + a % K + (a >= K ? -j : j)) % K;
}
int first(const R& x) {
  for (int i = 0; i < K; i++)
    if (x[i]) return i;
  return K;
}
void reduce(R& v, const R& w, int p) {
  if (!v[p]) return;
  i64 x = w[p], y = v[p], g = 0;
  i64 b[2 * K];
  for (int i = 0; i < 2 * K; i++) {
    b[i] = x * v[i] - y * w[i];
    g = gcd(g, b[i]);
  }
  if (!g) {
    v = {};
    return;
  }
  for (int i = 0; i < 2 * K; i++) {
    i64 z = b[i] / g;
    assert(abs(z) < lim);
    v[i] = z;
  }
}
// Integer primitive scaled reduced row echelon form using only source pivots.
void normal(M& A) {
  int r = 0;
  for (int p = 0; p < K && r < (int)A.size(); p++) {
    int t = r;
    while (t < (int)A.size() && !A[t][p]) t++;
    if (t == (int)A.size()) continue;
    swap(A[t], A[r]);
    R& w = A[r];
    int g = 0;
    for (int a : w) g = gcd(g, a);
    if (w[p] < 0) g = -g;
    if (g != 1)
      for (int& a : w) a /= g;
    for (int i = 0; i < (int)A.size(); i++)
      if (i != r) reduce(A[i], w, p);
    r++;
  }
  for (int i = r; i < (int)A.size(); i++) assert(A[i] == R{});
  A.resize(r);
}
void target(M& A) {
  int best = 0;
  for (int t = 1; t < 2 * K; t++) {
    int d = 0;
    for (auto& w : A) {
      for (int i = 0; i < K && !d; i++)
        d = w[K + perm[t][i]] - w[K + perm[best][i]];
      if (d) break;
    }
    if (d < 0) best = t;
  }
  if (best)
    for (auto& w : A) {
      R v = w;
      for (int j = 0; j < K; j++) w[K + j] = v[K + perm[best][j]];
    }
}
M orient(const M& A, int t) {
  M B = A;
  for (size_t i = 0; i < A.size(); i++)
    for (int j = 0; j < K; j++) B[i][j] = A[i][perm[t][j]];
  normal(B);
  target(B);
  return B;
}
M source(M A) {
  for (R& v : A) fill(v.begin() + K, v.end(), 0);
  return A;
}
M transposepair(M A) {
  for (R& v : A)
    for (int j = 0; j < K; j++) swap(v[j], v[j + K]);
  return A;
}
// Recover and check each linear correspondence on the span of all input rays.
void validate(const M& A) {
  for (auto& v : A)
    assert(accumulate(v.begin(), v.begin() + K, 0LL) ==
           accumulate(v.begin() + K, v.end(), 0LL));
  auto arcs = [&](int side) {
    vector<vector<i64>> B;
    for (int a = 0; a < K; a++) {
      vector<i64> x(A.size());
      for (int l = 0; l < K - 1; l++) {
        for (size_t i = 0; i < A.size(); i++) x[i] += A[i][side + (a + l) % K];
        B.push_back(x);
      }
    }
    sort(B.begin(), B.end());
    return B;
  };
  assert(arcs(0) == arcs(K));
}
M canonical(const M& A) {
  M best;
  for (int t = 0; t < 2 * K; t++) {
    M W = orient(A, t);
    if (best.empty() || W < best) best.swap(W);
  }
  return best;
}
vector<M> read(int argc, char** argv) {
  vector<M> C;
  for (int b = 1; b < argc; b++) {
    ifstream f(argv[b]);
    assert(f);
    string line;
    vector<M> T;
    while (getline(f, line)) {
      const char* s = line.c_str();
      M A;
      while (*s) {
        R row;
        for (int& v : row) {
          while (*s == ' ') s++;
          assert(isdigit(*s));
          v = 0;
          while (isdigit(*s)) v = 10 * v + (*s++ - '0');
          assert(v < lim);
        }
        A.push_back(row);
        while (*s == ' ') s++;
      }
      assert(!A.empty());
      normal(A);
      validate(A);
      T.push_back(canonical(A));
      T.push_back(canonical(transposepair(A)));
    }
    sort(T.begin(), T.end());
    T.erase(unique(T.begin(), T.end()), T.end());
    cerr << argv[b] << " directed orbits " << T.size() << endl;
    C.insert(C.end(), make_move_iterator(T.begin()),
             make_move_iterator(T.end()));
  }
  sort(C.begin(), C.end());
  C.erase(unique(C.begin(), C.end()), C.end());
  return C;
}
using Vec = array<int, K>;
int mod(int x) {
  int a = x % P;
  return a < 0 ? a + P : a;
}
int inv[P] = {};
vector<Vec> saturated(M A) {
  // Fraction-free elimination with a p-unit pivot in each primitive row.
  vector<Vec> B;
  for (int i = 0; i < (int)A.size(); i++) {
    R& w = A[i];
    int p = 0;
    while (p < K && w[p] % P == 0) p++;
    assert(p < K);
    for (int j = i + 1; j < (int)A.size(); j++) reduce(A[j], w, p);
    Vec v{};
    for (int k = 0; k < K; k++) v[k] = mod(w[k]);
    B.push_back(v);
  }
  return B;
}
using Id = uint32_t;
using Entry = pair<Id, Id>;
void bucket(vector<Entry>& T, int pos, const vector<Vec>& B, Vec x, Id id,
            bool started) {
  if (pos < (int)B.size()) {
    for (int i = 0; i < (started ? P : 2); i++) {
      bucket(T, pos + 1, B, x, id, started || i);
      for (int j = 0; j < K; j++) x[j] = (x[j] + B[pos][j]) % P;
    }
    return;
  }
  if (!started) return;
  Id best = UINT_MAX;
  int mask = 0;
  for (int t = 0; t < 2 * K; t++) {
    int scale = 0;
    Id h = 0;
    for (int j = 0; j < K; j++) {
      int v = x[perm[t][j]];
      if (!scale && v) scale = inv[v];
      h = h * P + v * scale % P;
    }
    if (h < best) {
      best = h;
      mask = 0;
    }
    if (h == best) mask |= 1 << t;
  }
  for (int t = 0; t < 2 * K; t++)
    if (mask >> t & 1) T.emplace_back(best, id * 2 * K + t);
}
vector<Entry> group(const vector<M>& C) {
  for (int i = 1; i < P; i++)
    for (int j = 1; j < P; j++)
      if (i * j % P == 1) inv[i] = j;
  vector<Entry> T;
  long long n[K + 1] = {};
  for (auto& A : C) n[A.size()]++;
  long long total = 0, e = 0;
  for (int d = 1; d <= K; d++) {
    e = P * e + 1;
    total += e * n[d];
    cerr << d << "D=" << n[d] << " ";
  }
  cerr << "predicted entries " << total << endl;
  T.reserve(total * 12 / 10);
  for (size_t i = 0; i < C.size(); i++)
    bucket(T, 0, saturated(source(C[i])), {}, i, false);
  sort(T.begin(), T.end());
  T.erase(unique(T.begin(), T.end()), T.end());
  return T;
}
#ifndef BOUND
#define BOUND 12
#endif
constexpr int limit = BOUND;
struct MapInfo {
  M X, equations;
  int pick[K];
  explicit MapInfo(const M& graph) {
    X = source(graph);
    int pivots = 0;
    for (auto& w : X) pivots |= 1 << first(w);
    for (int j = 0; j < K; j++)
      if (!(pivots >> j & 1)) {
        R f{};
        f[j] = 1;
        for (auto& w : X) {
          int p = first(w);
          if (!w[j]) continue;
          R h{};
          h[p] = w[p];
          h[j] = w[j];
          i64 g = gcd(abs(w[p]), abs(f[j] * i64(h[j])));
          for (int i = 0; i < K; i++) {
            i64 a = i == p ? -i64(f[j]) * h[j] / g : f[i] * (w[p] / g);
            assert(abs(a) < lim);
            f[i] = a;
          }
        }
        for (auto& w : X) {
          i64 v = 0;
          for (int u = 0; u < K; u++) v += i64(f[u]) * w[u];
          assert(!v);
        }
        equations.push_back(f);
      }
    for (int j = 0; j < K; j++) {
      int s = 0;
      for (int a = 0; a < K && !s; a++) {
        int mask = 0;
        for (int l = 0; l < K - 1 && !s; l++) {
          mask |= 1 << ((a + l) % K);
          bool eq = true;
          for (auto& w : graph) {
            i64 v = 0;
            for (int i = 0; i < K; i++)
              if (mask >> i & 1) v += w[i];
            if (v != w[j + K]) {
              eq = false;
              break;
            }
          }
          if (eq) s = mask;
        }
      }
      assert(s);
      pick[j] = s;
    }
  }
  M image(const M& F) const {
    M A = F;
    for (auto& w : A)
      for (int j = 0; j < K; j++) {
        i64 v = 0;
        for (int i = 0; i < K; i++)
          if (pick[j] >> i & 1) v += w[i];
        assert(abs(v) < lim);
        w[K + j] = v;
      }
    target(A);
    return A;
  }
};
bool contained(const M& A, int a, const MapInfo& H, int b) {
  if (A.size() >= H.X.size()) return false;
  M F = source(A);
  for (size_t i = 0; i < A.size(); i++) {
    for (int j = 0; j < K; j++) F[i][perm[b][j]] = A[i][perm[a][j]];
    for (auto& f : H.equations) {
      i64 z = 0;
      for (int u = 0; u < K; u++) z += i64(f[u]) * F[i][u];
      if (z) return false;
    }
  }
  M W = H.image(F);
  for (size_t i = 0; i < A.size(); i++)
    for (int j = K; j < 2 * K; j++)
      if (W[i][j] != A[i][j]) return false;
  return true;
}
// Try finding a larger graph containing this one using a single residue.
// A deletion requires exact containment and equality of the restricted map.
void prune(const vector<M>& C, vector<Entry>& T) {
  struct Choice {
    size_t a = 0, b = 0;
    int orient = 0;
    bool keep = true;
  };
  vector<Choice> X(C.size());
  for (size_t a = 0, b; a < T.size(); a = b) {
    for (b = a + 1; b < T.size() && T[b].first == T[a].first; b++) {
    }
    for (size_t i = a; i < b; i++) {
      auto& x = X[T[i].second / (2 * K)];
      if (!x.b || x.b - x.a > b - a)
        x = {a, b, int(T[i].second % (2 * K)), true};
    }
  }
  vector<MapInfo> pool;
  pool.reserve(C.size());
  for (auto& W : C) pool.emplace_back(W);
  long long classes[K + 1] = {};
  for (size_t i = 0; i < C.size(); i++) {
    auto& x = X[i];
    assert(x.b);
    for (size_t j = x.a; j < x.b; j++) {
      int k = T[j].second / (2 * K), b = T[j].second % (2 * K);
      if (contained(C[i], x.orient, pool[k], b)) {
        x.keep = false;
        break;
      }
    }
    if (x.keep) classes[C[i].size()]++;
  }
  T.erase(remove_if(T.begin(), T.end(),
                    [&](Entry e) { return !X[e.second / (2 * K)].keep; }),
          T.end());
  cerr << "retained ";
  for (int i = 1; i <= K; i++) cerr << i << "D=" << classes[i] << " ";
  cerr << endl;
}
int main(int argc, char **argv) {
  assert(argc > 1);
  init();
  const auto C = read(argc, argv);
  auto T = group(C);
  prune(C, T);
  set<M> G;
  for (auto [point, entry] : T) G.insert(C[entry / (2 * K)]);
  int symmetric = 0, total = 0;
  map<int, int> histogram;
  for (const auto& A : G) {
    auto B = canonical(transposepair(A));
    assert(G.count(B));
    if (A == B) symmetric++;
    if (B < A) continue;
    histogram[A.size()]++;
    ++total;
    for (auto& row : A)
      for (int v : row) cout << v << " ";
    cout << "\n";
  }
  assert(2 * total - symmetric == int(G.size()));
  for (auto [d, count] : histogram) cerr << d << "D=" << count << " ";
  cerr << "unordered=" << total << " selftranspose=" << symmetric
       << " directed=" << G.size() << "\n";
  return 0;
}
