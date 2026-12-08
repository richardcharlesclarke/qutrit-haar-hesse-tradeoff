#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
constexpr int n = 729;
constexpr int radix[] = {1, 3, 9, 27, 81, 243};
constexpr int powers[] = {1, 3, 9, 27, 81, 243};
int digits[n][6], prod[n][n], neg[n];
array<int, 4> a{};
map<uint64_t, array<int, 4>> reps;
long long total = 0;
void record() {
  total++;
  uint64_t best = UINT64_MAX;
  // Choose the lexicographically smallest list of sorted site columns over
  // all choices of the four projective row signs. Sorting quotients by S6.
  for (int signs = 0; signs < 16; signs++) {
    int col[6] = {};
    for (int r = 0; r < 4; r++)
      for (int j = 0; j < 6; j++)
        col[j] = 3 * col[j] + digits[(signs >> r) & 1 ? neg[a[r]] : a[r]][j];
    sort(col, col + 6);
    uint64_t key = 0;
    for (auto x : col)
      key = 81 * key + x;
    best = min(best, key);
  }
  reps.emplace(best, a);
}
int main() {
  vector<int> bal;
  for (int v = 0; v < n; v++) {
    int x = v, t = 0, s = 0, first = 0;
    for (int i = 0; i < 6; i++) {
      int d = x % 3;
      x /= 3;
      digits[v][i] = d;
      s += d;
      if (!first)
        first = d;
      t += (d ? 3 - d : 0) * radix[i];
    }
    neg[v] = t;
    if (s % 3 == 0 && first == 1)
      bal.push_back(v);
  }
  for (int u : bal)
    for (int v : bal) {
      int s = 0;
      for (int j = 0; j < 6; j++)
        s += digits[u][j] * digits[v][j];
      prod[u][v] = s % 3;
    }
  for (int u : bal)
    for (int v : bal)
      if (!prod[u][v])
        for (int w : bal)
          if (!prod[u][w] && !prod[v][w])
            for (int z : bal)
              if (!prod[u][z] && !prod[v][z] && !prod[w][z]) {
                a = {u, v, w, z};
                record();
              }
  cerr << total << " tuples in " << reps.size() << " classes\n";
  for (auto [k, cl] : reps) {
    for (int x : cl)
      cout << x << " ";
    cout << "\n";
  }
}
