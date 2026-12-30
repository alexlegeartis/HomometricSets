#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;

// A separate small-n calculation. Each word of successive gaps is tested
// against all 12 dihedral relabellings. The coverage check uses labelled
// subsets.
using Dist = array<unsigned char, 15>;
void brute(int n) {
  vector<Dist> reps;
  long long binom = 1;
  for (int k = 1; k <= 6; k++) binom = binom * (n + 1 - k) / k;
  reps.reserve(binom / (2 * n) + 10000);
  long long check = 0;
  for (int a = 1; 6 * a <= n; a++)
    for (int b = a; 5 * a + b <= n; b++)
      for (int c = a; 4 * a + b + c <= n; c++)
        for (int d = a; 3 * a + b + c + d <= n; d++)
          for (int e = a; 2 * a + b + c + d + e <= n; e++) {
            int f = n - a - b - c - d - e, s[6] = {a, b, c, d, e, f};
            int stab = 0;
            bool canon = true;
            for (int i = 0; i < 6 && canon; i++)
              if (s[i] == a)
                for (int dir : {-1, 1}) {
                  int j = 1;
                  for (; j < 6; j++) {
                    int val = s[(i + dir * j + 6) % 6];
                    if (val < s[j]) {
                      canon = false;
                      break;
                    }
                    if (val > s[j]) break;
                  }
                  if (j == 6) stab++;
                }
            if (!canon) continue;
            assert(stab && (2 * n) % stab == 0);
            check += 2 * n / stab;
            int p[6] = {0, a, a + b, a + b + c, a + b + c + d, n - f};
            Dist D;
            int k = 0;
            for (int i = 0; i < 6; i++)
              for (int j = 0; j < i; j++) {
                int dx = p[i] - p[j];
                D[k++] = min(dx, n - dx);
              }
            sort(D.begin(), D.end());
            reps.push_back(D);
          }
  assert(check == binom);
  sort(reps.begin(), reps.end());
  int counts[6] = {};
  for (size_t i = 0, j; i < reps.size(); i = j) {
    for (j = i + 1; j < reps.size() && reps[j] == reps[i]; j++) {
    }
    assert(j - i <= 5);
    counts[j - i]++;
  }
#pragma omp ordered
  {
    cout << n << ' ' << reps.size();
    for (int m = 1; m <= 5; m++) cout << ' ' << counts[m];
    cout << endl;
  }
}
int main(int argc, char** argv) {
  int bound = argc > 1 ? atoi(argv[1]) : 80;
  assert(bound >= 6 && bound <= 125);
#pragma omp parallel for schedule(dynamic) ordered
  for (int n = 6; n <= bound; n++) brute(n);
}
