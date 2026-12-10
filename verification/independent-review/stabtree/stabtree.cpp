// Reviewer's third, structurally different check of the weighted support functions.
// Representation: stabilizer GROUPS and exact PROJECTIONS in the 81-dim decoded sector
// (no decode maps, no ray table). Child vector for outcome j of Pauli P is
//   y = sum_t w^{-jt} P^t x   (= 3 * eigenprojection),
// so after three levels stored vectors are 27x true. Next measurements are enumerated as
// the centralizer of the current group modulo the group and scalars. The leaf test is
// frame-free: a logical state y is a Clifford image of N iff, for some logical Pauli Z',
// exactly one Z'-eigencomponent vanishes and the other two are related by a power of a
// conjugate logical Pauli X' times a cube root of unity. Objectives (alpha,beta):
// haar (3,2), strange (1,0), joint (7,2). Root score = sum of alpha|v|^2+beta|w|^2 over
// accepted leaves / 27  (i.e. 27 * physical squared norms), maximised per objective.
#include <array>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <set>
#include <string>
#include <vector>
using namespace std;
typedef long long ll;
struct Z { ll a = 0, b = 0; };
static inline Z add(Z x, Z y) { return {x.a + y.a, x.b + y.b}; }
static inline Z mul(Z x, Z y) { return {x.a*y.a - x.b*y.b, x.a*y.b + x.b*y.a - x.b*y.b}; }
static inline bool eq(Z x, Z y) { return x.a == y.a && x.b == y.b; }
static inline bool isz(Z x) { return x.a == 0 && x.b == 0; }
static inline ll nrm(Z x) { return x.a*x.a - x.a*x.b + x.b*x.b; }
static inline Z wp(int e, Z x) { e = ((e % 3) + 3) % 3; if (!e) return x; if (e == 1) return {-x.b, x.a - x.b}; return {x.b - x.a, -x.a}; }
typedef array<Z, 81> Vec;
typedef array<int, 8> P8;   // (r1..r4, s1..s4), operator Z^s X^r, big-endian coordinates
static const int NQ = 4;
static inline int dig(int x, int i) { static const int p[4] = {27, 9, 3, 1}; return x / p[i] % 3; }
static int addv[81][81];   // index of x + r
static int dotv[81][81];   // x . s mod 3
void init() {
    for (int x = 0; x < 81; ++x) for (int r = 0; r < 81; ++r) {
        int y = 0, d = 0;
        for (int i = 0; i < NQ; ++i) { y = 3*y + (dig(x, i) + dig(r, i)) % 3; d += dig(x, i) * dig(r, i); }
        addv[x][r] = y; dotv[x][r] = d % 3;
    }
}
static inline int enc(const int* v) { int x = 0; for (int i = 0; i < NQ; ++i) x = 3*x + v[i]; return x; }
// apply Z^s X^r: |x> -> w^{s.(x+r)} |x+r>
Vec applyP(const P8& p, const Vec& x) {
    int r = enc(&p[0]), s = enc(&p[4]); Vec y{};
    for (int i = 0; i < 81; ++i) { int t = addv[i][r]; y[t] = wp(dotv[t][s], x[i]); }
    return y;
}
int symp(const P8& p, const P8& q) { int v = 0; for (int i = 0; i < NQ; ++i) v += p[4+i]*q[i] - p[i]*q[4+i]; return ((v % 3) + 3) % 3; }
// canonical representative of p modulo span(G) and scalars; G given in reduced echelon form
struct Group { vector<P8> rows; vector<int> piv; };
P8 reduce(const Group& G, P8 p) {
    for (size_t k = 0; k < G.rows.size(); ++k) {
        int c = p[G.piv[k]];
        if (c) for (int i = 0; i < 8; ++i) p[i] = ((p[i] - c*G.rows[k][i]) % 3 + 3) % 3;
    }
    int f = -1; for (int i = 0; i < 8; ++i) if (p[i]) { f = i; break; }
    if (f >= 0 && p[f] == 2) for (int i = 0; i < 8; ++i) p[i] = (2*p[i]) % 3;
    return p;
}
bool isZero(const P8& p) { for (int v : p) if (v) return false; return true; }
Group extend(const Group& G, P8 p) {
    p = reduce(G, p); Group H = G; int f = -1; for (int i = 0; i < 8; ++i) if (p[i]) { f = i; break; }
    // make p's pivot entry 1 (reduce already did) and eliminate it from existing rows
    for (auto& row : H.rows) { int c = row[f]; if (c) for (int i = 0; i < 8; ++i) row[i] = ((row[i] - c*p[i]) % 3 + 3) % 3; }
    H.rows.push_back(p); H.piv.push_back(f); return H;
}
vector<P8> allP;
vector<P8> logical_dirs(const Group& G) {
    set<P8> seen; vector<P8> out;
    for (const P8& p : allP) {
        bool ok = true; for (auto& g : G.rows) if (symp(p, g)) { ok = false; break; }
        if (!ok) continue;
        P8 q = reduce(G, p); if (isZero(q)) continue;
        if (seen.insert(q).second) out.push_back(q);
    }
    return out;
}
Vec child(const P8& p, const Vec& x, int j) {
    Vec y = x, cur = x;
    for (int t = 1; t < 3; ++t) { cur = applyP(p, cur); for (int i = 0; i < 81; ++i) y[i] = add(y[i], wp(-j*t, cur[i])); }
    return y;
}
bool zeroVec(const Vec& x) { for (auto& z : x) if (!isz(z)) return false; return true; }
bool cubeRootMultiple(const Vec& a, const Vec& b) {   // a == zeta * b, zeta in {1,w,w^2}
    for (int e = 0; e < 3; ++e) { bool ok = true; for (int i = 0; i < 81 && ok; ++i) if (!eq(a[i], wp(e, b[i]))) ok = false; if (ok) return true; }
    return false;
}
bool parallel(const Vec& a, const Vec& b) {   // a, b proportional (either may be zero)
    int i0 = -1; for (int i = 0; i < 81; ++i) if (!isz(a[i])) { i0 = i; break; }
    if (i0 < 0) return true;
    for (int i = 0; i < 81; ++i) if (!eq(mul(b[i], a[i0]), mul(a[i], b[i0]))) return false;
    return true;
}
bool inOrbit(const Vec& y, const vector<P8>& L) {   // L: the 4 logical directions of a leaf
    for (const P8& zp : L) {
        array<Vec, 3> c; int nz = 0, zi = -1;
        for (int mu = 0; mu < 3; ++mu) { c[mu] = child(zp, y, mu); if (zeroVec(c[mu])) { ++nz; zi = mu; } }
        if (nz != 1) continue;
        int m1 = (zi + 1) % 3, m2 = (zi + 2) % 3;
        for (const P8& xp : L) {
            if (!symp(zp, xp)) continue;
            Vec t = c[m1];
            for (int r = 1; r <= 2; ++r) { t = applyP(xp, t); if (cubeRootMultiple(t, c[m2])) return true; }
        }
    }
    return false;
}
const int NOBJ = 3; const ll AL[NOBJ] = {3, 1, 7}, BE[NOBJ] = {2, 0, 2};
typedef array<ll, NOBJ> Sc;
Sc leaf(const array<Vec, 3>& B, const vector<P8>& L) {
    Sc z{}; if (!zeroVec(B[0])) return z;
    if (!parallel(B[1], B[2])) return z;
    const Vec& y = zeroVec(B[1]) ? B[2] : B[1];
    if (zeroVec(y)) return z;
    if (!inOrbit(y, L)) return z;
    ll sv = 0, sw = 0; for (int i = 0; i < 81; ++i) { sv += nrm(B[1][i]); sw += nrm(B[2][i]); }
    for (int o = 0; o < NOBJ; ++o) z[o] = AL[o]*sv + BE[o]*sw;
    return z;
}
Sc node(const Group& G, const array<Vec, 3>& B, int level) {   // level = measurements done
    Sc best{};
    vector<P8> D = logical_dirs(G);
    for (const P8& p : D) {
        Group H = extend(G, p);
        Sc tot{};
        vector<P8> LL; if (level == 2) LL = logical_dirs(H);
        for (int j = 0; j < 3; ++j) {
            array<Vec, 3> C; for (int k = 0; k < 3; ++k) C[k] = child(p, B[k], j);
            Sc s = (level == 2) ? leaf(C, LL) : node(H, C, level + 1);
            for (int o = 0; o < NOBJ; ++o) tot[o] += s[o];
        }
        for (int o = 0; o < NOBJ; ++o) best[o] = max(best[o], tot[o]);
    }
    return best;
}
int main(int argc, char** argv) {
    init();
    for (int m = 1; m < 6561; ++m) { P8 p; int x = m; for (int i = 7; i >= 0; --i) { p[i] = x % 3; x /= 3; } allP.push_back(p); }
    array<Vec, 3> B{}; ifstream fc(argv[1]);
    for (int i = 0; i < 81; ++i) for (int k = 0; k < 3; ++k) fc >> B[k][i].a >> B[k][i].b;
    string label;
    while (cin >> label) {   // 8-trit root label: r1..r4 s1..s4 (operator Z^s X^r, same direction as X^r Z^s)
        P8 p; for (int i = 0; i < 8; ++i) p[i] = label[i] - '0';
        Group G0; Group H = extend(G0, p);
        Sc tot{};
        for (int j = 0; j < 3; ++j) {
            array<Vec, 3> C; for (int k = 0; k < 3; ++k) C[k] = child(p, B[k], j);
            Sc s = node(H, C, 1);
            for (int o = 0; o < NOBJ; ++o) tot[o] += s[o];
        }
        printf("%s", label.c_str());
        for (int o = 0; o < NOBJ; ++o) { if (tot[o] % 27) { printf("\tNONINT"); } else printf("\t%lld", tot[o] / 27); }
        printf("\n"); fflush(stdout);
    }
}
