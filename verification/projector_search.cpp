// Adaptation of Claude Opus 5.5's independent implementation for the first preprint.
// Conventions differ from the packet: big-endian points, logical Pauli Z^s X^r,
// pivot = LAST nonzero coordinate, projective rep = first nonzero of (r,s) equals 1,
// Full u column tracked, target rays read from rays.txt (independent Clifford
// closure), sector columns read from columns.txt (independent monomial expansion).
// Arithmetic exact in Z[w], w^2 = -1 - w, int64.
#include <array>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <algorithm>
#include <stdexcept>
#include <vector>
using namespace std;
typedef long long ll;
struct Z { ll a = 0, b = 0; };
static inline Z mul(Z x, Z y) { return {x.a*y.a - x.b*y.b, x.a*y.b + x.b*y.a - x.b*y.b}; }
static inline Z add(Z x, Z y) { return {x.a + y.a, x.b + y.b}; }
static inline bool eq(Z x, Z y) { return x.a == y.a && x.b == y.b; }
static inline bool isz(Z x) { return x.a == 0 && x.b == 0; }
static inline ll nrm(Z x) { return x.a*x.a - x.a*x.b + x.b*x.b; }
static inline Z wp(int e, Z x) {  // w^e * x
    e = ((e % 3) + 3) % 3;
    if (e == 0) return x;
    if (e == 1) return {-x.b, x.a - x.b};
    return {x.b - x.a, -x.a};
}
static int P3[6] = {1, 3, 9, 27, 81, 243};
static int PW[9] = {1, 3, 9, 27, 81, 243, 729, 2187, 6561};
// big-endian digits: point index p, coordinate i (0 = most significant)
static inline int dig(int p, int i, int n) { return p / P3[n - 1 - i] % 3; }

struct Term { int parent; int e; };
struct Dir { int encoded; bool diag; vector<array<vector<Term>, 3>> child; };  // child[c][j] = terms
vector<Dir> dirs[5];

void build(int n) {
    int N = P3[n];
    vector<int> r(n), s(n);
    for (int rs = 0; rs < P3[n] * P3[n]; ++rs) {
        // rs encodes concatenated (r,s) big-endian, length 2n
        int first = -1, val = 0;
        for (int i = 0; i < 2 * n; ++i) {
            int d = rs / PW[2 * n - 1 - i] % 3;
            if (i < n) r[i] = d; else s[i - n] = d;
            if (d && first < 0) { first = i; val = d; }
        }
        if (first < 0 || val != 1) continue;
        Dir D; bool rz = true; for (int i = 0; i < n; ++i) if (r[i]) rz = false;
        D.diag = rz;
        D.encoded = rs;
        D.child.assign(N / 3, {});
        if (rz) {
            int piv = -1; for (int i = 0; i < n; ++i) if (s[i]) piv = i;
            for (int p = 0; p < N; ++p) {
                int sx = 0; for (int i = 0; i < n; ++i) sx += s[i] * dig(p, i, n);
                int j = sx % 3;
                int c = 0; for (int i = 0; i < n; ++i) if (i != piv) c = 3 * c + dig(p, i, n);
                D.child[c][j].push_back({p, 0});
            }
        } else {
            int piv = -1; for (int i = 0; i < n; ++i) if (r[i]) piv = i;
            int sr = 0; for (int i = 0; i < n; ++i) sr += s[i] * r[i]; sr %= 3;
            for (int b = 0; b < N; ++b) {
                if (dig(b, piv, n) != 0) continue;
                int sb = 0; for (int i = 0; i < n; ++i) sb += s[i] * dig(b, i, n); sb %= 3;
                int c = 0; for (int i = 0; i < n; ++i) if (i != piv) c = 3 * c + dig(b, i, n);
                for (int j = 0; j < 3; ++j)
                    for (int t = 0; t < 3; ++t) {
                        int x = 0; for (int i = 0; i < n; ++i) x = 3 * x + (dig(b, i, n) + t * r[i]) % 3;
                        // eigvec of Z^s X^r with eigenvalue w^j: coeff w^{t(sb-j) + sr t(t+1)/2}; bra = conj
                        int e = -(t * (sb - j) + sr * (t * (t + 1) / 2));
                        D.child[c][j].push_back({x, e});
                    }
            }
        }
        dirs[n].push_back(D);
    }
    if ((int)dirs[n].size() != (P3[n] * P3[n] - 1) / 2) { cerr << "bad count\n"; exit(1); }
}

vector<array<Z, 3>> rays;
ll weight_v, weight_w;

ll leaf(const array<array<Z, 3>, 3>& L) {  // L[row][col], cols u,v,w
    for (int i = 0; i < 3; ++i) if (!isz(L[i][0])) return 0;
    for (int i = 0; i < 3; ++i) for (int j = i + 1; j < 3; ++j)
        if (!eq(mul(L[i][1], L[j][2]), mul(L[j][1], L[i][2]))) return 0;
    bool vnz = false, wnz = false;
    for (int i = 0; i < 3; ++i) { if (!isz(L[i][1])) vnz = true; if (!isz(L[i][2])) wnz = true; }
    if (!vnz && !wnz) return 0;
    int col = vnz ? 1 : 2;
    bool in = false;
    for (auto& y : rays) {
        bool g = true;
        for (int i = 0; i < 3 && g; ++i) for (int j = i + 1; j < 3 && g; ++j)
            if (!eq(mul(L[i][col], y[j]), mul(L[j][col], y[i]))) g = false;
        if (g) { in = true; break; }
    }
    if (!in) return 0;
    ll sv = 0, sw = 0;
    for (int i = 0; i < 3; ++i) { sv += nrm(L[i][1]); sw += nrm(L[i][2]); }
    return weight_v * sv + weight_w * sw;
}

ll best(const vector<array<Z, 3>>& B, int n);
ll dirscore(const vector<array<Z, 3>>& B, int n, const Dir& D) {
    ll tot = 0;
    for (int j = 0; j < 3; ++j) {
        vector<array<Z, 3>> C(P3[n - 1]);
        for (int c = 0; c < P3[n - 1]; ++c)
            for (auto& t : D.child[c][j])
                for (int k = 0; k < 3; ++k) C[c][k] = add(C[c][k], wp(t.e, B[t.parent][k]));
        if (n - 1 == 1) {
            array<array<Z, 3>, 3> L; for (int i = 0; i < 3; ++i) L[i] = C[i];
            tot += leaf(L);
        } else tot += best(C, n - 1);
    }
    return D.diag ? 3 * tot : tot;
}
ll best(const vector<array<Z, 3>>& B, int n) {
    ll m = 0;
    for (auto& D : dirs[n]) m = max(m, dirscore(B, n, D));
    return m;
}

int main(int argc, char** argv) {
    if (argc != 4) return EXIT_FAILURE;
    const string objective = argv[1];
    if (objective == "haar") { weight_v = 3; weight_w = 2; }
    else if (objective == "strange") { weight_v = 1; weight_w = 0; }
    else if (objective == "joint") { weight_v = 7; weight_w = 2; }
    else return EXIT_FAILURE;

    for (int n = 2; n <= 4; ++n) build(n);
    ifstream ray_file(argv[2]), column_file(argv[3]);
    for (int i = 0; i < 36; ++i) {
        array<Z, 3> ray;
        for (auto& z : ray) {
            if (!(ray_file >> z.a >> z.b)) throw runtime_error("invalid target ray table");
        }
        rays.push_back(ray);
    }
    vector<array<Z, 3>> columns(81);
    for (auto& row : columns) {
        for (auto& z : row) {
            if (!(column_file >> z.a >> z.b)) throw runtime_error("invalid column table");
        }
    }
    ll u = 0, v = 0, w = 0;
    for (const auto& row : columns) {
        u += nrm(row[0]); v += nrm(row[1]); w += nrm(row[2]);
    }
    if (u != 1 || v != 20 || w != 30) throw runtime_error("unexpected input columns");
    for (const Dir& dir : dirs[4]) {
        for (int i = 0; i < 8; ++i) cout << dir.encoded / PW[7-i] % 3;
        cout << '\t' << dirscore(columns, 4, dir) << '\n';
    }
    return EXIT_SUCCESS;
}
