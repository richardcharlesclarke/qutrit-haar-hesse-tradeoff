// Full physical Weyl-character calculation. Input is the output of seeds.py.
// p=65521 is prime, p=1 mod 3. A nonzero determinant modulo p refutes rank one.
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
using Row = array<int, 12>;
constexpr int p = 65521, N = 729, V = N * N;
int mod3(int a) { return (a % 3 + 3) % 3; }
int mod(long long a) { return int((a % p + p) % p); }
int word_sum[N][N], word_dot[N][N], word_negative[N];
int add(int a, int b) {
  return N * word_sum[a / N][b / N] + word_sum[a % N][b % N];
}
int minuslabel(int a) {
  return N * word_negative[a / N] + word_negative[a % N];
}
int bracket(int a, int b) {
  return mod3(word_dot[a / N][b % N] - word_dot[a % N][b / N]);
}
Row torow(int a) {
  Row v{};
  for (int i = 0, x = a / N, z = a % N; i < 6; i++, x /= 3, z /= 3) {
    v[2 * i] = x % 3;
    v[2 * i + 1] = z % 3;
  }
  return v;
}
int label(Row v) {
  int x = 0, z = 0;
  for (int i = 5; i >= 0; i--) {
    x = 3 * x + v[2 * i];
    z = 3 * z + v[2 * i + 1];
  }
  return x * N + z;
}
vector<Row> rref(vector<Row> a) {
  size_t r = 0;
  for (int j = 0; j < 12 && r < a.size(); j++) {
    size_t k = r;
    while (k < a.size() && !a[k][j])
      k++;
    if (k == a.size())
      continue;
    swap(a[r], a[k]);
    int s = a[r][j];
    for (int &e : a[r])
      e = mod3(e * s);
    for (size_t i = 0; i < a.size(); i++)
      if (i != r && a[i][j]) {
        s = a[i][j];
        for (int t = j; t < 12; t++)
          a[i][t] = mod3(a[i][t] - s * a[r][t]);
      }
    r++;
  }
  a.resize(r);
  return a;
}
vector<int> quotient(const vector<int> &basis) {
  vector<Row> b, constraints;
  for (int w : basis) {
    Row a = torow(w), t{};
    b.push_back(a);
    for (int j = 0; j < 6; j++) {
      t[2 * j] = mod3(-a[2 * j + 1]);
      t[2 * j + 1] = a[2 * j];
    }
    constraints.push_back(t);
  }
  auto R = rref(constraints);
  vector<int> piv;
  for (auto a : R) {
    int i = 0;
    while (!a[i])
      i++;
    piv.push_back(i);
  }
  vector<int> ex;
  for (int f = 0; f < 12; f++)
    if (find(piv.begin(), piv.end(), f) == piv.end()) {
      Row u{};
      u[f] = 1;
      for (size_t j = 0; j < R.size(); j++)
        u[piv[j]] = mod3(-R[j][f]);
      auto nb = b;
      nb.push_back(u);
      if (rref(nb).size() > b.size()) {
        b.push_back(u);
        ex.push_back(label(u));
      }
    }
  assert(ex.size() == 12 - 2 * basis.size());
  return ex;
}
vector<int> span(const vector<int> &b) {
  vector<int> g{0};
  for (int w : b) {
    int n = g.size();
    g.resize(3 * n);
    for (int i = 0; i < n; i++) {
      g[i + n] = add(g[i], w);
      g[i + n + n] = add(g[i], minuslabel(w));
    }
  }
  return g;
}
bool line(int z) {
  if (!z)
    return false;
  while (z % 3 == 0)
    z /= 3;
  return z % 3 == 1;
}
int unitline(int z) { return line(z) ? z : word_negative[z]; }
array<int, 3> phase;
constexpr int npair = 7;
int tables[npair][V];
void init() {
  for (int a = 0; a < N; a++)
    for (int b = 0; b < N; b++) {
      int i = a, j = b, k = 1;
      for (int t = 0; t < 6; t++, i /= 3, j /= 3, k *= 3) {
        int x = i % 3, y = j % 3;
        word_sum[a][b] += k * mod3(x + y);
        word_dot[a][b] += x * y;
        if (!b)
          word_negative[a] += mod3(-x) * k;
      }
      word_dot[a][b] %= 3;
    }
  for (int z = 2; z < p; z++)
    if (mod(1LL * z * z + z + 1) == 0) {
      phase = {1, z, mod(1LL * z * z)};
      break;
    }
  const int a[][3][2] = {{{0, 0}, {1, 0}, {-1, 0}},
                         {{1, 2}, {3, -2}, {2, 3}},
                         {{-2, 3}, {1, 1}, {5, -1}}};
  const int pairs[][2] = {{0, 0}, {1, 1}, {0, 1}, {1, 0},
                          {2, 2}, {0, 2}, {2, 0}};
  int grid[npair][3][3] = {};
  for (int h = 0; h < npair; h++)
    for (int x = 0; x < 3; x++)
      for (int z = 0; z < 3; z++)
        for (int k = 0; k < 3; k++) {
          auto l = a[pairs[h][0]][(k + x) % 3], b = a[pairs[h][1]][k];
          auto bra = mod(l[0] + 1LL * l[1] * phase[2]),
               ket = mod(b[0] + 1LL * b[1] * phase[1]);
          grid[h][x][z] =
              mod(grid[h][x][z] +
                  1LL * mod(1LL * bra * ket) * phase[(2 * x * z + z * k) % 3]);
        }
  for (int h = 0; h < npair; h++)
    for (int i = 0; i < V; i++) {
      int x = i / N, z = i % N;
      int v = 1;
      for (int k = 0; k < 6; k++, x /= 3, z /= 3)
        v = mod(1LL * v * grid[h][x % 3][z % 3]);
      tables[h][i] = v;
    }
}
using Arr = array<int, 243>;
void character_transform(const vector<int> &g, int h, Arr &a) {
  for (int i = 0; i < 243; i++)
    a[i] = tables[h][g[i]];
  for (int s = 1; s < 243; s *= 3)
    for (int k = 0; k < 243; k += 3 * s)
      for (int j = 0; j < s; j++) {
        int x = a[k + j], y = a[k + j + s], z = a[k + j + 2 * s];
        a[k + j] = mod(x + y + z);
        a[k + j + s] = mod(x + 1LL * phase[2] * y + 1LL * phase[1] * z);
        a[k + j + 2 * s] = mod(x + 1LL * phase[1] * y + 1LL * phase[2] * z);
      }
}
struct Count {
  long long seeds = 0, groups = 0, coherent = 0, tested = 0, rankone = 0,
            maybe = 0;
};
array<Count, 6> totals;
int initialrank;
map<pair<int, int>, int> ratios;
void inspect_code(const vector<int> &basis, const vector<bool> &allowed) {
  auto &n = totals[initialrank];
  n.groups++;
  vector<int> coll;
  vector<int> shifts;
  for (int a = 0; a < 3; a++)
    for (int b = 0; b < 3; b++) {
      int c = 364 * N * a + 364 * b, s = 0, k = 1;
      for (int w : basis) {
        s += k * bracket(w, c);
        k *= 3;
      }
      shifts.push_back(s);
      if (!s && line(a + 3 * b))
        coll.push_back(c);
    }
  if (coll.size() > 1)
    return; // commutes with the entire collective group, no advantage available
  auto g = span(basis);
  // Every remaining extension is checked, including those with a collective
  // logical Pauli.
  n.coherent++;
  // For the unnormalised Strange vector, each character value is a real
  // Eisenstein integer between 0 and 64*243. Its least nonnegative residue
  // mod 65521 is therefore its actual value, including for comparisons.
  Arr vals[npair];
  character_transform(g, 0, vals[0]);
  vector<int> alive;
  for (int l = 0; l < 243; l++)
    if (allowed[l % allowed.size()] && vals[0][l]) {
      int s = 0;
      for (int shift : shifts)
        s += vals[0][word_sum[l][shift]];
      if (9 * vals[0][l] > s)
        alive.push_back(l);
    }
  if (alive.empty())
    return;
  n.tested += alive.size();
  // A rank-one compression makes each two-vector Gram determinant vanish.
  for (int h = 1; h < npair; h += 3) {
    for (int t = 0; t < 3; t++)
      character_transform(g, h + t, vals[h + t]);
    alive.erase(remove_if(alive.begin(), alive.end(),
                          [&](int l) {
                            return mod(1LL * vals[0][l] * vals[h][l] -
                                       1LL * vals[h + 1][l] * vals[h + 2][l]) !=
                                   0;
                          }),
                alive.end());
    if (alive.empty())
      return;
  }
  n.rankone += alive.size();
  // The projected Strange vector must be a Clifford encoding of Norrell.
  // Each nonidentity logical displacement then has mean of modulus 1/2.
  int t = quotient(basis).at(0);
  vector<int> next = g;
  for (size_t j = 0; j < g.size(); j++)
    next[j] = add(g[j], t);
  Arr moment, momentconj;
  character_transform(next, 0, moment);
  for (size_t j = 0; j < g.size(); j++)
    next[j] = add(g[j], minuslabel(t));
  character_transform(next, 0, momentconj);
  for (int l : alive) {
    if (mod(4LL * moment[l] * momentconj[l] - 1LL * vals[0][l] * vals[0][l]) !=
        0)
      continue;
    n.maybe++;
    int s = 0;
    for (int shift : shifts)
      s += vals[0][word_sum[l][shift]];
    ratios[{vals[0][l], s}]++;
    if (n.maybe <= 4) {
      cout << "candidate ";
      for (auto w : basis)
        cout << w << " ";
      cout << "; " << l << " " << vals[0][l] << " " << s << endl;
    }
  }
}
void extend_seed(vector<int> w, vector<bool> allowed) {
  auto qb = quotient(w), q = span(qb);
  vector<int> lines;
  for (int i = 1; i < (int)q.size(); i++)
    if (line(i))
      lines.push_back(i);
  // A rank-four seed needs a line. A rank-three seed needs a commuting
  // two-plane. The first two of its four projective lines represent it once.
  if (w.size() == 4)
    for (auto j : lines) {
      w.push_back(q[j]);
      inspect_code(w, allowed);
      w.pop_back();
    }
  else if (w.size() == 3)
    for (auto i : lines)
      for (auto j : lines) {
        if (i >= j || bracket(q[i], q[j]))
          continue;
        if (unitline(word_sum[i][j]) < j ||
            unitline(word_sum[i][word_negative[j]]) < j)
          continue;
        w.push_back(q[i]);
        w.push_back(q[j]);
        inspect_code(w, allowed);
        w.pop_back();
        w.pop_back();
      }
  else
    assert(false);
}
void positiveControl() {
  // Endpoint A in the published paper, sector (1,0), record (0,0,1).
  // Tests are collective X, collective Z, d, b-c and c in decoded coordinates.
  vector<int> basis{364 * N, 364, 83, 63, 29};
  int l = 1 + 81;
  auto g = span(basis);
  Arr v[npair];
  for (int h = 0; h < npair; h++)
    character_transform(g, h, v[h]);
  for (int h : {1, 4})
    assert(mod(1LL * v[0][l] * v[h][l] - 1LL * v[h + 1][l] * v[h + 2][l]) == 0);
  assert(v[0][l] == 162);
  for (int t : quotient(basis)) {
    Arr m[2];
    auto next = g;
    for (int sign = 0; sign < 2; sign++) {
      for (int i = 0; i < 243; i++)
        next[i] = add(g[i], sign ? minuslabel(t) : t);
      character_transform(next, 0, m[sign]);
    }
    assert(mod(4LL * m[0][l] * m[1][l] - 1LL * v[0][l] * v[0][l]) == 0);
  }
  cout << "Published positive control: exact Norrell record A/001, named "
          "probability "
       << v[0][l] << "/15552 = 1/96." << endl;
}

int main(int argc, char **argv) {
  init();
  positiveControl();
  ifstream in(argc > 1 ? argv[1] : "seeds.txt");
  assert(in);
  int r, n, entry, seed = 0;
  while (in >> r) {
    vector<int> b(r);
    for (int &v : b)
      in >> v;
    in >> n;
    vector<bool> allowed(r == 3 ? 27 : 81);
    while (n--) {
      in >> entry;
      allowed[entry] = true;
    }
    seed++;
    initialrank = r;
    totals[r].seeds++;
    extend_seed(b, allowed);
  }
  for (int r : {3, 4}) {
    auto n = totals[r];
    cout << "rank " << r << " seeds " << n.seeds << " extensions " << n.groups
         << " noncommuting " << n.coherent << " above_orbit_mean " << n.tested
         << " after_gram_tests " << n.rankone << " after_norrell_test "
         << n.maybe << endl;
  }
  for (auto [k, v] : ratios)
    cout << k.first << "," << k.second << " " << v << endl;
  return (totals[3].seeds != 84 || totals[4].seeds != 1889 || totals[3].maybe ||
          totals[4].maybe)
             ? 1
             : 0;
}
