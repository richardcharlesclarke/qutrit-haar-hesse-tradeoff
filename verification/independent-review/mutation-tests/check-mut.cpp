// Mutation-testing harness derived from check-leaves.cpp (certificate copy,
// sha256 5f57912851d6dd31...). Default flags reproduce the original logic.
// Flags (argv after the seeds file):
//   ge          : use 9*val >= sum instead of 9*val > sum
//   nocoll      : do not skip codes commuting with the whole collective group
//   nogram      : disable both Gram determinant tests
//   gram1/gram2 : keep only the first / second Gram test
//   nonorrell   : disable the Norrell moment test
//   negshift    : use l - shift instead of l + shift for collective shifts
//   badconj     : do not conjugate the bra (use omega instead of omega^2)
//   altroot     : use the other primitive cube root of unity mod p
//   tidx=K      : use logical Weyl t = quotient(basis)[K] (K=0,1) or K=2 for t0+t1, K=3 for t0-t1
//   tinL        : MUTANT: use t = basis[0] (an element of L) in the moment test
//   p=PRIME     : use another prime p = 1 mod 3
//   strangeY    : MUTANT: replace Gram probe 1 by the Strange vector itself (Y=T)
//   matchA      : report survivors S6-equivalent to the published A/001 record
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>
using namespace std;
using Row = array<int, 12>;
int p = 65521;
constexpr int N = 729, V = N * N;
bool GE = false, NOCOLL = false, NOGRAM1 = false, NOGRAM2 = false,
     NONORRELL = false, NEGSHIFT = false, BADCONJ = false, ALTROOT = false,
     TINL = false, STRANGEY = false, MATCHA = false;
int TIDX = 0;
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
static int tables[npair][V];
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
  int found = 0;
  for (int z = 2; z < p; z++)
    if (mod(1LL * z * z + z + 1) == 0) {
      found++;
      phase = {1, z, mod(1LL * z * z)};
      if (!ALTROOT || found == 2)
        break;
    }
  assert(found >= 1);
  assert(mod(1LL * phase[1] * phase[1] * phase[1]) == 1 && phase[1] != 1);
  cerr << "p=" << p << " omega->" << phase[1] << " omega^2->" << phase[2]
       << endl;
  int a[][3][2] = {{{0, 0}, {1, 0}, {-1, 0}},
                   {{1, 2}, {3, -2}, {2, 3}},
                   {{-2, 3}, {1, 1}, {5, -1}}};
  if (STRANGEY)
    for (int k = 0; k < 3; k++)
      for (int c = 0; c < 2; c++)
        a[1][k][c] = a[0][k][c];
  const int pairs[][2] = {{0, 0}, {1, 1}, {0, 1}, {1, 0},
                          {2, 2}, {0, 2}, {2, 0}};
  int grid[npair][3][3] = {};
  int conjph = BADCONJ ? phase[1] : phase[2];
  for (int h = 0; h < npair; h++)
    for (int x = 0; x < 3; x++)
      for (int z = 0; z < 3; z++)
        for (int k = 0; k < 3; k++) {
          auto l = a[pairs[h][0]][(k + x) % 3], b = a[pairs[h][1]][k];
          auto bra = mod(l[0] + 1LL * l[1] * conjph),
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
  long long seeds = 0, groups = 0, coherent = 0, tested = 0, atmean = 0,
            kill1 = 0, kill2 = 0, rankone = 0, maybe = 0, maybe_atmean = 0,
            matchedA = 0, colleq = 0;
};
array<Count, 6> totals;
int initialrank;
map<pair<int, int>, long long> ratios;      // survivors of all enabled tests
map<pair<int, int>, long long> ratios_gram; // survivors of Gram tests
// S6 canonical comparison with A/001
set<vector<pair<int, int>>> Aforms;
int perms[720][6];
int permlabel(int lab, const int *pi) {
  Row v = torow(lab), w{};
  for (int i = 0; i < 6; i++) {
    w[2 * pi[i]] = v[2 * i];
    w[2 * pi[i] + 1] = v[2 * i + 1];
  }
  return label(w);
}
vector<pair<int, int>> form(const vector<int> &g, int l, const int *pi) {
  vector<pair<int, int>> f;
  for (int i = 0; i < 243; i++) {
    int lam = 0;
    for (int k = 0, ii = i, ll = l; k < 5; k++, ii /= 3, ll /= 3)
      lam += (ii % 3) * (ll % 3);
    f.push_back({pi ? permlabel(g[i], pi) : g[i], lam % 3});
  }
  sort(f.begin(), f.end());
  return f;
}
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
      if (NEGSHIFT)
        s = word_negative[s];
      shifts.push_back(s);
      if (!s && line(a + 3 * b))
        coll.push_back(c);
    }
  if (coll.size() > 1) {
    n.colleq++;
    if (!NOCOLL)
      return;
  }
  auto g = span(basis);
  n.coherent++;
  Arr vals[npair];
  character_transform(g, 0, vals[0]);
  vector<int> alive;
  for (int l = 0; l < 243; l++)
    if (allowed[l % allowed.size()] && vals[0][l]) {
      int s = 0;
      for (int shift : shifts)
        s += vals[0][word_sum[l][shift]];
      if (GE ? 9 * vals[0][l] >= s : 9 * vals[0][l] > s) {
        alive.push_back(l);
        if (9 * vals[0][l] == s)
          n.atmean++;
      }
    }
  if (alive.empty())
    return;
  n.tested += alive.size();
  for (int h = 1; h < npair; h += 3) {
    if ((h == 1 && NOGRAM1) || (h == 4 && NOGRAM2))
      continue;
    for (int t = 0; t < 3; t++)
      character_transform(g, h + t, vals[h + t]);
    size_t before = alive.size();
    alive.erase(remove_if(alive.begin(), alive.end(),
                          [&](int l) {
                            return mod(1LL * vals[0][l] * vals[h][l] -
                                       1LL * vals[h + 1][l] * vals[h + 2][l]) !=
                                   0;
                          }),
                alive.end());
    (h == 1 ? n.kill1 : n.kill2) += before - alive.size();
    if (alive.empty())
      return;
  }
  n.rankone += alive.size();
  for (int l : alive) {
    int s = 0;
    for (int shift : shifts)
      s += vals[0][word_sum[l][shift]];
    ratios_gram[{vals[0][l], s}]++;
  }
  int t;
  auto qv = quotient(basis);
  if (TINL)
    t = basis[0];
  else if (TIDX < 2)
    t = qv.at(TIDX);
  else if (TIDX == 2)
    t = add(qv[0], qv[1]);
  else
    t = add(qv[0], minuslabel(qv[1]));
  vector<int> next = g;
  for (size_t j = 0; j < g.size(); j++)
    next[j] = add(g[j], t);
  Arr moment, momentconj;
  character_transform(next, 0, moment);
  for (size_t j = 0; j < g.size(); j++)
    next[j] = add(g[j], minuslabel(t));
  character_transform(next, 0, momentconj);
  for (int l : alive) {
    if (!NONORRELL &&
        mod(4LL * moment[l] * momentconj[l] - 1LL * vals[0][l] * vals[0][l]) !=
            0)
      continue;
    n.maybe++;
    int s = 0;
    for (int shift : shifts)
      s += vals[0][word_sum[l][shift]];
    if (9 * vals[0][l] == s)
      n.maybe_atmean++;
    ratios[{vals[0][l], s}]++;
    if (MATCHA && Aforms.count(form(g, l, nullptr)))
      n.matchedA++;
    if (n.maybe <= 3) {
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
bool positiveControl() {
  vector<int> basis{364 * N, 364, 83, 63, 29};
  int l = 1 + 81;
  auto g = span(basis);
  Arr v[npair];
  for (int h = 0; h < npair; h++)
    character_transform(g, h, v[h]);
  bool ok = true;
  for (int h : {1, 4}) {
    bool z = mod(1LL * v[0][l] * v[h][l] - 1LL * v[h + 1][l] * v[h + 2][l]) == 0;
    cout << "  PC gram probe " << (h == 1 ? 1 : 2) << " det==0: " << z << endl;
    ok &= z;
  }
  cout << "  PC val " << v[0][l] << endl;
  ok &= v[0][l] == 162;
  auto qv = quotient(basis);
  vector<int> ts = {qv[0], qv[1], add(qv[0], qv[1]),
                    add(qv[0], minuslabel(qv[1]))};
  if (TINL)
    ts = {basis[0], basis[2]};
  for (int t : ts) {
    Arr m[2];
    auto next = g;
    for (int sign = 0; sign < 2; sign++) {
      for (int i = 0; i < 243; i++)
        next[i] = add(g[i], sign ? minuslabel(t) : t);
      character_transform(next, 0, m[sign]);
    }
    bool z = mod(4LL * m[0][l] * m[1][l] - 1LL * v[0][l] * v[0][l]) == 0;
    cout << "  PC moment t=" << t << " ok: " << z << endl;
    ok &= z;
  }
  // build S6 forms of A/001
  int pi[6] = {0, 1, 2, 3, 4, 5}, c = 0;
  do {
    memcpy(perms[c++], pi, sizeof pi);
  } while (next_permutation(pi, pi + 6));
  for (int k = 0; k < 720; k++)
    Aforms.insert(form(g, l, perms[k]));
  cout << "  PC distinct S6 images of A/001: " << Aforms.size() << endl;
  return ok;
}

int main(int argc, char **argv) {
  for (int i = 2; i < argc; i++) {
    string f = argv[i];
    if (f == "ge") GE = true;
    else if (f == "nocoll") NOCOLL = true;
    else if (f == "nogram") NOGRAM1 = NOGRAM2 = true;
    else if (f == "gram1") NOGRAM2 = true;
    else if (f == "gram2") NOGRAM1 = true;
    else if (f == "nonorrell") NONORRELL = true;
    else if (f == "negshift") NEGSHIFT = true;
    else if (f == "badconj") BADCONJ = true;
    else if (f == "altroot") ALTROOT = true;
    else if (f == "tinL") TINL = true;
    else if (f == "strangeY") STRANGEY = true;
    else if (f == "matchA") MATCHA = true;
    else if (f.rfind("tidx=", 0) == 0) TIDX = atoi(f.c_str() + 5);
    else if (f.rfind("p=", 0) == 0) p = atoi(f.c_str() + 2);
    else { cerr << "unknown flag " << f << endl; return 2; }
  }
  init();
  bool pc = positiveControl();
  cout << "positive control passes: " << pc << endl;
  ifstream in(argv[1]);
  assert(in);
  int r, n, entry;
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
    initialrank = r;
    totals[r].seeds++;
    extend_seed(b, allowed);
  }
  for (int r : {3, 4}) {
    auto n = totals[r];
    cout << "rank " << r << " seeds " << n.seeds << " extensions " << n.groups
         << " fullcollcommuting " << n.colleq << " inspected " << n.coherent
         << " passfilter " << n.tested << " (of which at_mean " << n.atmean
         << ") killed_gram1 " << n.kill1 << " killed_gram2 " << n.kill2
         << " after_gram " << n.rankone << " after_norrell " << n.maybe
         << " (at_mean " << n.maybe_atmean << ")";
    if (MATCHA)
      cout << " S6-equal-to-A001 " << n.matchedA;
    cout << endl;
  }
  cout << "final survivors (val,sum) -> count; " << ratios.size()
       << " distinct" << endl;
  int shown = 0;
  for (auto [k, v] : ratios)
    if (shown++ < 60)
      cout << "  " << k.first << "," << k.second << " " << v << endl;
  // summary of Gram survivors by 9val-sum sign
  long long gabove = 0, geq = 0;
  int maxnum = 0, maxden = 1;
  for (auto [k, v] : ratios_gram) {
    if (9 * k.first > k.second) gabove += v; else geq += v;
    if (1LL * k.first * maxden * 9 > 0 &&
        1LL * 9 * k.first * maxden > 1LL * maxnum * k.second) {
      maxnum = 9 * k.first;
      maxden = k.second;
    }
  }
  cout << "gram survivors: above_mean " << gabove << " at_mean " << geq
       << " max 9val/sum = " << maxnum << "/" << maxden << " = "
       << (double)maxnum / maxden << endl;
  return 0;
}
