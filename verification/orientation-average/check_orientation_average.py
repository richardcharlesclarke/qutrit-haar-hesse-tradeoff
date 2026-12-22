#!/usr/bin/env python3
"""Reproducible check for the proposed section "Orientation-averaged optimality".

Part 1 (seconds, numpy only) checks every finite or numerical fact used by the
proof other than the exhaustive tree search:
  * the 216-element single-qutrit Clifford group and its action on Sym^6(C^3);
  * the mode projectors P_v, P_w: ranks 8 and 8, orthogonal, complementary to the
    12-dimensional span of stabilizer sixth powers, and commuting with all 216
    Cliffords; the commutant of the Clifford group on that complement has
    dimension 2;
  * D^{(x)6} acts on the v and w' modes of sector (1,0) with different phases;
  * v(s) = 5/6, w(s) = 0, Haar means of v and w are 2/7;
  * protocol A: p_A = (3/5) v + (4/5) w, built gate by gate from its tree;
  * protocol B: rebuilt from its tree with an exactness test of every record;
    its Clifford orbit average equals (11/15) v + (22/45) w; p_B(s) = 11/18;
  * the planar polygon argument in exact rational arithmetic;
  * statistics on Haar-random inputs.
Part 2 (--search, a few minutes, needs a C++17 compiler) reruns the paper's two
published Bellman searches with the new leaf weight (0,1) and checks that the
maximum root score is 648, i.e. y <= 4/5.

Usage, from the repository root:
  python3 -I verification/orientation-average/check_orientation_average.py
  python3 -I verification/orientation-average/check_orientation_average.py --search
(--search optionally takes the path of a verification/ folder holding column_search.cpp,
projector_search.cpp, rays.txt and columns.txt; by default it uses this repository's.)
"""
import itertools, math, sys, os, shutil, subprocess, tempfile
from fractions import Fraction as Fr
import numpy as np

TOL = 1e-9
w3 = np.exp(2j * np.pi / 3)
rng = np.random.default_rng(20261222)
failures = []


def close(a, b, atol=1e-9):
    """Absolute-tolerance comparison (numpy's allclose also adds rtol=1e-5; we do not)."""
    return bool(np.all(np.abs(np.asarray(a) - np.asarray(b)) <= atol))


def check(cond, msg):
    print(("ok    " if cond else "FAIL  ") + msg)
    if not cond:
        failures.append(msg)


# ---------------------------------------------------------------- group
F = np.array([[w3 ** (x * y) for x in range(3)] for y in range(3)]) / np.sqrt(3)
D = np.diag([w3 ** (x * x) for x in range(3)])
X = np.roll(np.eye(3), 1, axis=0)          # X|x> = |x+1>
Z = np.diag([w3 ** x for x in range(3)])


def same_ray(U, V):
    return abs(abs(np.trace(U.conj().T @ V)) - 3) < 1e-8


G = [np.eye(3, dtype=complex)]
frontier = list(G)
while frontier:
    new = []
    for U in frontier:
        for g in (F, D, X, Z):
            V = g @ U
            if not any(same_ray(V, W) for W in G):
                G.append(V)
                new.append(V)
    frontier = new
check(len(G) == 216, f"single-qutrit Clifford group modulo phase has {len(G)} elements (expect 216)")

# ---------------------------------------------------------------- Sym^6
MONS = [m for m in itertools.product(range(7), repeat=3) if sum(m) == 6]
N28 = len(MONS)
MULT = np.array([math.sqrt(math.factorial(6) / np.prod([math.factorial(a) for a in m])) for m in MONS])


def sym6(psi):
    """Coordinates of psi^{(x)6} in the orthonormal monomial basis of Sym^6; psi has shape (..., 3)."""
    psi = np.asarray(psi)
    out = np.ones(psi.shape[:-1] + (N28,), dtype=complex)
    for j, m in enumerate(MONS):
        out[..., j] = MULT[j] * psi[..., 0] ** m[0] * psi[..., 1] ** m[1] * psi[..., 2] ** m[2]
    return out


def haar(n):
    z = rng.normal(size=(n, 3)) + 1j * rng.normal(size=(n, 3))
    return z / np.linalg.norm(z, axis=1)[:, None]


PTS = haar(3 * N28)
CP = sym6(PTS)                     # rows c(psi)
CP_pinv = np.linalg.pinv(CP)


def fit_functional(fun):
    """Row vector r with fun(psi) = r . c(psi) for a homogeneous sextic fun."""
    r = CP_pinv @ fun(PTS)
    test = haar(50)
    assert close(sym6(test) @ r, fun(test), atol=1e-9)
    return r


def rep(U):
    """Matrix R(U) on Sym^6 with c(U psi) = R(U) c(psi)."""
    return (CP_pinv @ sym6(PTS @ U.T)).T


R = [rep(U) for U in G]


def V_k(f, k):
    return sum(w3 ** (k * t) * f[..., (t + 1) % 3] ** 3 * f[..., (t - 1) % 3] ** 3 for t in range(3))


def W_k(f, k):
    return f[..., 0] * f[..., 1] * f[..., 2] * sum(w3 ** (k * t) * f[..., t] ** 3 for t in range(3))


def sector_rotation(p, q):
    if q == 0:
        return np.eye(3, dtype=complex), p
    e = (-p * pow(q, -1, 3)) % 3
    return F @ np.linalg.matrix_power(D, e), (-q) % 3


SECTORS = [(p, q) for p in range(3) for q in range(3) if (p, q) != (0, 0)]

rv, rw = [], []
for p, q in SECTORS:
    C, k = sector_rotation(p, q)
    rv.append(np.sqrt(20 / 3) * fit_functional(lambda P, C=C, k=k: V_k(P @ C.T, k)))
    rw.append(np.sqrt(10) * fit_functional(lambda P, C=C, k=k: W_k(P @ C.T, k)))
Mv = sum(np.outer(r.conj(), r) for r in rv)       # c^H Mv c = sum |r.c|^2 = v(psi)
Mw = sum(np.outer(r.conj(), r) for r in rw)


def v_of(psi):
    c = sym6(psi)
    return np.real(np.einsum('...i,ij,...j->...', c.conj(), Mv, c))


def w_of(psi):
    c = sym6(psi)
    return np.real(np.einsum('...i,ij,...j->...', c.conj(), Mw, c))


# stabilizer states and their span
STAB = []
for U in G:
    v = U[:, 0]
    k = int(np.argmax(np.abs(v) > 1e-6))
    v = v * abs(v[k]) / v[k]
    if not any(abs(abs(np.vdot(s, v)) - 1) < 1e-8 for s in STAB):
        STAB.append(v)
check(len(STAB) == 12, f"{len(STAB)} single-qutrit stabilizer states (expect 12)")
B12 = sym6(np.array(STAB)).T
check(np.linalg.matrix_rank(B12, 1e-8) == 12, "the 12 stabilizer sixth powers are linearly independent")
Qs, _ = np.linalg.qr(B12)
Pstab = Qs @ Qs.conj().T
Q = np.eye(N28) - Pstab

# ---------------------------------------------------------------- Schur part
ev = np.linalg.eigvalsh(Mv)
ew = np.linalg.eigvalsh(Mw)
check(close(Mv @ Mv, Mv, atol=TOL) and abs(np.trace(Mv) - 8) < TOL, "P_v is a projector of rank 8")
check(close(Mw @ Mw, Mw, atol=TOL) and abs(np.trace(Mw) - 8) < TOL, "P_w is a projector of rank 8")
check(close(Mv @ Mw, 0, atol=TOL), "P_v P_w = 0")
check(close(Mv + Mw, Q, atol=TOL), "P_v + P_w = Q (complement of the stabilizer span in Sym^6)")
inv_err = max(max(np.abs(Rg.conj().T @ M @ Rg - M).max() for M in (Mv, Mw)) for Rg in R)
check(inv_err < 1e-8, f"P_v and P_w commute with all 216 Cliffords (max error {inv_err:.1e})")
comm = sum(abs(np.trace(Rg @ Q)) ** 2 for Rg in R) / len(R)
check(abs(comm - 2) < 1e-8, f"commutant of the Clifford group on Q has dimension {comm:.6f} (expect 2)")
# D on sector (1,0): V_1(Df) = V_1(f), W_1(Df) = w^2 W_1(f)
f = haar(5)
Df = f @ D.T
check(close(V_k(Df, 1), V_k(f, 1)) and close(W_k(Df, 1), w3 ** 2 * W_k(f, 1)),
      "D multiplies V_1 by 1 and W_1 by w^2: distinct phases on the v and w' modes of sector (1,0)")

s = np.array([0, 1, -1]) / np.sqrt(2)
check(abs(v_of(s) - 5 / 6) < TOL and abs(w_of(s)) < TOL, f"v(s) = {v_of(s):.12f} (5/6), w(s) = {w_of(s):.1e} (0)")
Nn = np.array([0, 1, 1]) / np.sqrt(2)
check(abs(v_of(Nn) - 5 / 18) < TOL and abs(w_of(Nn) - 5 / 12) < TOL,
      f"Norrell input: v = {v_of(Nn):.12f} (5/18), w = {w_of(Nn):.12f} (5/12); p_A = 1/2, p_Bbar = 11/27, ratio 27/22")
check(abs(np.trace(Mv) / 28 - 2 / 7) < TOL and abs(np.trace(Mw) / 28 - 2 / 7) < TOL,
      "Haar means: E v = E w = tr P / 28 = 2/7")

# ---------------------------------------------------------------- protocols from their trees
NORRELL = np.array([0, 1, 1]) / np.sqrt(2)
RAYS = []
for U in G:
    r = U @ NORRELL
    if not any(abs(abs(np.vdot(x, r)) - 1) < 1e-8 for x in RAYS):
        RAYS.append(r)
check(len(RAYS) == 36, f"Clifford orbit of the Norrell ray has {len(RAYS)} rays (expect 36)")

WORDS = [(a, b, c, d) for a in range(3) for b in range(3) for c in range(3) for d in range(3)]


def orbit_amp(f, word, k):
    """Unnormalized amplitude sqrt(3) x Eq. (orbit): sum_t w^{kt} prod_m f_{t+w_m}."""
    full = (0,) + word + ((-sum(word)) % 3,)
    tot = 0
    for t in range(3):
        term = w3 ** (k * t)
        for x in full:
            term = term * f[..., (x + t) % 3]
        tot = tot + term
    return tot


def tree_records(protocol, k, f):
    """{record: (3-vector of output amplitudes over random inputs f, probability denominator)}."""
    recs = {}
    for (a, b, c, d) in WORDS:
        if protocol == 'A':
            i = d
            j = (b - c) % 3 if i == 0 else (b + c) % 3
            h = c if i == j else (a + c) % 3
            out = a if i == j else c
            rec, phase, den = (i, j, h), 0, 3
        else:
            i = (a - b + c) % 3
            if i == 0:
                j = b
                m = (c + d) % 3 if j == 0 else c
                out, phase, den = d, 0, 3
                # computational readouts: the record fixes these coordinates
            else:
                # X readouts on c, then on d (j = 0) or b (j != 0); sum over the measured values
                for j in range(3):
                    for m in range(3):
                        e = d if j == 0 else b      # second X readout: on d if j = 0, else on b
                        out = b if j == 0 else d    # output: b if j = 0, else d
                        rec = (i, j, m)
                        sign = 1 if k == 1 else -1     # k = 2: negate each Fourier readout
                        coeff = w3 ** (sign * (j * c + m * e)) / 3.0
                        vec, _ = recs.setdefault(rec, (np.zeros(f.shape[:-1] + (3,), complex), 3))  # 1/3 already in coeff
                        vec[..., out] += coeff * orbit_amp(f, (a, b, c, d), k)
                continue
            rec = (i, j, m)
        vec, _ = recs.setdefault(rec, (np.zeros(f.shape[:-1] + (3,), complex), den))
        vec[..., out] += orbit_amp(f, (a, b, c, d), k)
    return recs


def accepted_records(protocol, k):
    """Records whose output is, for random inputs, always on one fixed Clifford image of the Norrell ray."""
    f = haar(6)
    acc = {}
    for rec, (vec, den) in tree_records(protocol, k, f).items():
        if np.abs(vec).max() < 1e-12:
            continue
        hit = None
        for r in RAYS:
            if all(np.linalg.norm(vec[n] - np.vdot(r, vec[n]) * r) < 1e-9 * max(1, np.linalg.norm(vec[n]))
                   for n in range(len(f))):
                hit = r
        if hit is not None:
            acc[rec] = den
    return acc


ACC = {(P, k): accepted_records(P, k) for P in 'AB' for k in (1, 2)}
check(all(len(ACC['A', k]) == 18 for k in (1, 2)), f"protocol A: {[len(ACC['A',k]) for k in (1,2)]} exact records (expect 18, 18)")
check(all(len(ACC['B', k]) == 16 for k in (1, 2)), f"protocol B: {[len(ACC['B',k]) for k in (1,2)]} exact records (expect 16, 16)")
paperB = {tuple(int(ch) for ch in s_) for s_ in "001 002 010 011 020 022 100 111 112 120 122 200 211 212 220 222".split()}
check(set(ACC['B', 1]) == paperB, "protocol B at k=1 accepts exactly the 16 records listed in the paper")


def p_protocol(P, psi):
    psi = np.atleast_2d(psi)
    tot = np.zeros(len(psi))
    for p, q in SECTORS:
        C, k = sector_rotation(p, q)
        f = psi @ C.T
        recs = tree_records(P, k, f)
        for rec, den in ACC[P, k].items():
            vec = recs[rec][0]
            tot += (np.abs(vec) ** 2).sum(axis=-1) / den
    return tot


T = haar(400)
vT, wT = v_of(T), w_of(T)
pA = p_protocol('A', T)
check(np.abs(pA - (0.6 * vT + 0.8 * wT)).max() < 1e-12, "p_A = (3/5) v + (4/5) w at 400 random inputs (A built from its tree)")
check(abs(p_protocol('A', s)[0] - 0.5) < 1e-12, "p_A(s) = 1/2")
check(abs(p_protocol('B', s)[0] - 11 / 18) < 1e-12, "p_B(s) = 11/18")
T40 = T[:40]
pB = p_protocol('B', T40)
pBbar = np.mean([p_protocol('B', T40 @ U.T) for U in G], axis=0)
target = 11 / 15 * vT[:40] + 22 / 45 * wT[:40]
check(np.abs(pBbar - target).max() < 1e-12, "orbit average of p_B = (11/15) v + (22/45) w at 40 random inputs (216 rotations each)")
dev = np.abs(pB - target).max() / target.max()
print(f"info  p_B itself is {'NOT ' if dev > 1e-9 else ''}Clifford invariant: max deviation from its orbit average {dev:.3f} of the largest value")
T2 = haar(4000)
pB2 = p_protocol('B', T2)
v2, w2 = v_of(T2), w_of(T2)
pBbar2, pA2 = 11 / 15 * v2 + 22 / 45 * w2, 0.6 * v2 + 0.8 * w2
rel = np.abs(pB2 - pBbar2) / pBbar2
beat = pB2 / np.maximum(pA2, pBbar2)
print(f"info  4000 Haar inputs: |p_B - p_Bbar|/p_Bbar max {rel.max():.3f}, mean {rel.mean():.3f}; "
      f"unaveraged B exceeds max(p_A, p_Bbar) on {np.mean(beat > 1 + 1e-12):.3f} of inputs, by up to a factor {beat.max():.4f}")
check(beat.max() > 1, "scope limit is real: the non-covariant protocol B beats the orientation-averaged bound at some inputs")

# ---------------------------------------------------------------- polygon argument, exact
# per-sector scores (I_v, I_w) = (540 x, 810 y); support values from the searches
Iv_max, Iw_max, joint_max = 396, 648, 3564            # (1,0), (0,1), (7,2)
A_pt, B_pt = (Fr(324), Fr(648)), (Fr(396), Fr(396))
# constraints a*Iv + b*Iw <= c, including Iv >= 0 and Iw >= 0; vertices = feasible pairwise intersections
cons = [(1, 0, Iv_max), (0, 1, Iw_max), (7, 2, joint_max), (-1, 0, 0), (0, -1, 0)]
inside = lambda P: all(a * P[0] + b * P[1] <= c for a, b, c in cons)
verts = set()
for (a1, b1, c1), (a2, b2, c2) in itertools.combinations(cons, 2):
    det = a1 * b2 - a2 * b1
    if det:
        P = (Fr(c1 * b2 - c2 * b1, det), Fr(a1 * c2 - a2 * c1, det))
        if inside(P):
            verts.add(P)
verts = sorted(verts)
check(verts == sorted([(Fr(0), Fr(0)), (Fr(396), Fr(0)), B_pt, A_pt, (Fr(0), Fr(648))]),
      f"vertices computed from the three support values: {[(int(a), int(b)) for a, b in verts]}")
# without the new bound I_w <= 648 the Haar line 3Iv+2Iw<=2268 and I_w <= 810 (y<=1) would allow (324,648)->(0,810)... check that (0, 810) is then feasible and beats A for w-heavy inputs
check(7 * 0 + 2 * 810 <= joint_max and 3 * 0 + 2 * 810 <= 2268, "without y<=4/5 the point (I_v,I_w)=(0,810), i.e. (x,y)=(0,1), would not be excluded by the paper's bounds")
check(all(inside(P) for P in verts), "polygon vertices satisfy I_v<=396, I_w<=648, 7I_v+2I_w<=3564")
check(7 * B_pt[0] + 2 * B_pt[1] == joint_max and B_pt[0] == Iv_max, "B is the corner I_v=396 on the joint line")
check(7 * A_pt[0] + 2 * A_pt[1] == joint_max and A_pt[1] == Iw_max, "A is the corner I_w=648 on the joint line")
check(3 * A_pt[0] + 2 * A_pt[1] == 2268 and all(3 * P[0] + 2 * P[1] <= 2268 for P in verts),
      "the Haar bound 3I_v+2I_w<=2268 is implied (redundant) and touches the polygon only at A")
check(A_pt == (Fr(3, 5) * 540, Fr(4, 5) * 810) and B_pt == (Fr(11, 15) * 540, Fr(22, 45) * 810),
      "A <-> (x,y) = (3/5,4/5), B <-> (11/15,22/45)")
ok = True
for a in range(0, 41):
    for b in range(0, 41):
        best = max(a * P[0] + b * P[1] for P in verts)
        ok &= best == max(a * A_pt[0] + b * A_pt[1], a * B_pt[0] + b * B_pt[1])
check(ok, "for every nonnegative weight pair on a 41x41 grid the polygon maximum sits at A or B")

# ---------------------------------------------------------------- statistics
Hn = 200000
P = haar(Hn)
# vectorized v, w (same functions as above, by formula)
vv = np.zeros(Hn); ww = np.zeros(Hn)
for p, q in SECTORS:
    C, k = sector_rotation(p, q)
    fP = P @ C.T
    vv += 20 / 3 * np.abs(V_k(fP, k)) ** 2
    ww += 10 * np.abs(W_k(fP, k)) ** 2
check(close(vv[:200], v_of(P[:200])) and close(ww[:200], w_of(P[:200])), "vectorized v, w agree with the projector forms")
pa = 0.6 * vv + 0.8 * ww
pb = 11 / 15 * vv + 22 / 45 * ww
print(f"info  {Hn} Haar inputs: A better on {np.mean(pa > pb):.4f}; A better iff 7w >= 3v; "
      f"max B/A {np.max(pb / pa):.6f} (bound 11/9 = {11/9:.6f}); max A/B {np.max(pa / pb):.6f} (bound 18/11 = {18/11:.6f})")
print(f"info  sample range of w/v: [{np.min(ww / vv):.4f}, {np.max(ww / vv):.4f}]; Haar means v {vv.mean():.4f}, w {ww.mean():.4f} (2/7 = {2/7:.4f})")
check(np.max(pb / pa) <= 11 / 9 + 1e-12, "B/A never exceeds 11/9 on the sample")


# ---------------------------------------------------------------- part 2: searches
def run_searches(verification_dir):
    tmp = tempfile.mkdtemp(prefix="orient-")
    for name in ("column_search.cpp", "projector_search.cpp", "rays.txt", "columns.txt"):
        shutil.copy(os.path.join(verification_dir, name), tmp)
    for name in ("column_search.cpp", "projector_search.cpp"):
        path = os.path.join(tmp, name)
        src = open(path).read()
        old = 'else if (objective == "joint") { weight_v = 7; weight_w = 2; }'
        assert src.count(old) == 1
        src = src.replace(old, old + '\n    else if (objective == "wonly") { weight_v = 0; weight_w = 1; }')
        open(path, "w").write(src)
        subprocess.run(["c++", "-O2", "-std=c++17", "-o", path[:-4], path], check=True)
    cmds = {"column_search": [os.path.join(tmp, "column_search"), "wonly"],
            "projector_search": [os.path.join(tmp, "projector_search"), "wonly",
                                 os.path.join(tmp, "rays.txt"), os.path.join(tmp, "columns.txt")]}
    procs = {n: subprocess.Popen(c, stdout=subprocess.PIPE, text=True) for n, c in cmds.items()}
    dists = {}
    for n, pr in procs.items():
        out, _ = pr.communicate()
        check(pr.returncode == 0, f"{n} exited normally")
        scores = [int(line.split()[-1]) for line in out.splitlines() if line.strip()]
        mx = max(scores)
        dists[n] = sorted(scores)
        hist = {sc: scores.count(sc) for sc in sorted(set(scores))}
        check(len(scores) == 3280 and mx == 648,
              f"{n} with leaf weight (0,1): {len(scores)} roots, max score {mx}, attained by {scores.count(mx)} roots (expect 3280 roots, max 648)")
        print(f"info  {n} score histogram {hist}")
    # the two programs index roots in different coordinate orders, so compare the multisets of root scores
    check(dists["column_search"] == dists["projector_search"], "the two programs give the same multiset of 3,280 root scores")


if "--search" in sys.argv:
    i = sys.argv.index("--search")
    # default: the verification/ folder of this repository (one level above this script)
    target = sys.argv[i + 1] if i + 1 < len(sys.argv) else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
    run_searches(target)
else:
    print("info  exhaustive searches skipped (pass --search to run them)")

print("\nALL CHECKS PASSED" if not failures else f"\n{len(failures)} CHECK(S) FAILED")
sys.exit(1 if failures else 0)
