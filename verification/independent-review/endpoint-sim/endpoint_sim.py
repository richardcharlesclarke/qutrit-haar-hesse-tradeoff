"""Reviewer's first-principles check of endpoints A and B in the 729-dim physical space.
Independent of packet code (endpoints.py). Builds, for every collective sector (p,q) != (0,0):
  K_rec = M_rec * Venc_k^dag * C^{x6} * P_{pq}      (3 x 729)
where Venc_k encodes the canonical-sector logical basis |z>_L = 3^{-1/2} sum_t w^{-kt}|x(z)+t>,
x(z) = (0,a,b,c,d,-a-b-c-d), and M_rec is the record's logical tree (computational and Fourier
readouts) as written in Section 5 of the manuscript.
Checks: exactness of each accepted record on Sym^6 (rank 1, ray in the Clifford orbit of N);
instrument validity; H via Tr(K Pi_sym K^dag)/28; p on all nine Strange translates; per-sector
(I_v, I_w); whether any REJECTED record is also exact with positive weight (would contradict
the bounds); positivity on samples; Prakash's two-copy filter on the nine translates and on
generic inputs."""
import numpy as np, itertools
from fractions import Fraction
from math import factorial
w = np.exp(2j*np.pi/3)
D = 729
digits = np.array(list(itertools.product(range(3), repeat=6)))
pw6 = 3**np.arange(5, -1, -1)
X1 = np.roll(np.eye(3), 1, axis=0); Z1 = np.diag([1, w, w**2])
F = np.array([[w**(x*y) for x in range(3)] for y in range(3)])/np.sqrt(3)
Dg = np.diag([w**(x*x) for x in range(3)])
S1 = np.diag([1, 1, w])
def kron6(A):
    out = np.array([[1.0+0j]])
    for _ in range(6): out = np.kron(out, A)
    return out
X6, Z6 = kron6(X1), kron6(Z1)
def Psec(p, q):
    return sum(w**(-p*a-q*b)*np.linalg.matrix_power(X6, a)@np.linalg.matrix_power(Z6, b) for a in range(3) for b in range(3))/9
types = [(a, b, 6-a-b) for a in range(7) for b in range(7-a)]
cnt = np.stack([(digits == j).sum(1) for j in range(3)], 1)
Dk = np.zeros((28, D))
for i, t in enumerate(types):
    m = (cnt == np.array(t)).all(1); Dk[i, m] = 1/np.sqrt(m.sum())
Psym = Dk.T @ Dk
# Clifford orbit of N
def rk(v):
    i = np.argmax(np.abs(v) > 1e-9); v = v*(abs(v[i])/v[i])
    return tuple((np.round(v.real, 6)+0.0).tolist()+(np.round(v.imag, 6)+0.0).tolist())
def uk(U): return rk(U.flatten())
grp = {uk(np.eye(3)): np.eye(3, dtype=complex)}; fr = [np.eye(3, dtype=complex)]
while fr:
    nw = []
    for U in fr:
        for g in (X1, Z1, F, S1):
            V = g @ U
            if uk(V) not in grp: grp[uk(V)] = V; nw.append(V)
    fr = nw
N = np.array([0, 1, 1])/np.sqrt(2)
orbN = {rk(U @ N) for U in grp.values()}
assert len(grp) == 216 and len(orbN) == 36

zs = list(itertools.product(range(3), repeat=4))
zidx = {z: i for i, z in enumerate(zs)}
def Venc(k):
    V = np.zeros((D, 81), complex)
    for zi, (a, b, c, d) in enumerate(zs):
        word = [0, a, b, c, d, (-a-b-c-d) % 3]
        for t in range(3):
            V[int(np.dot([(x+t) % 3 for x in word], pw6)), zi] += w**(-k*t)/np.sqrt(3)
    return V

def tree_B(i, j, m):
    """3 x 81 logical map for record (i,j,m) of circuit B (frame of Section 5)."""
    M = np.zeros((3, 81), complex)
    for (a, b, c, d) in zs:
        if (a - b + c) % 3 != i: continue
        col = zidx[(a, b, c, d)]
        if i == 0:
            if b != j: continue
            if j == 0 and (c + d) % 3 != m: continue
            if j != 0 and c != m: continue
            M[d, col] += 1                      # output coordinate d
        else:
            amp_c = w**(j*c)/np.sqrt(3)         # X readout on c, eigenbra w^{jc}/sqrt3
            if j == 0:
                M[b, col] += amp_c * w**(m*d)/np.sqrt(3)   # X on d, output b
            else:
                M[d, col] += amp_c * w**(m*b)/np.sqrt(3)   # X on b, output d
    return M

def tree_A(i, j, m):
    M = np.zeros((3, 81), complex)
    for (a, b, c, d) in zs:
        ii = d
        jj = (b - c) % 3 if ii == 0 else (b + c) % 3
        mm = c if ii == jj else (a + c) % 3
        if (ii, jj, mm) != (i, j, m): continue
        # the line: the remaining free coordinate; order points by a canonical parameter
        free = a if ii == jj else c
        M[free, zidx[(a, b, c, d)]] += 1
    return M

ACC_B1 = ["001", "002", "010", "011", "020", "022", "100", "111", "112", "120", "122", "200", "211", "212", "220", "222"]
def acc_B(k):
    out = []
    for r in ACC_B1:
        i, j, m = map(int, r)
        if k == 2 and i != 0: j, m = (-j) % 3, (-m) % 3
        out.append((i, j, m))
    return out
TABLE_A = {(0, 0): 0, (0, 1): 1, (0, 2): 2, (1, 0): 1, (1, 1): 2, (1, 2): 1, (2, 0): 2, (2, 1): 2, (2, 2): 1}
def acc_A(k):
    return [(i, j, m) for i in range(3) for j in range(3) for m in range(3) if m != TABLE_A[(i, j)]]

def is_exact(Kd):
    """Kd = K restricted to Sym^6 (3x28). Exact iff rank<=1 with range ray in orbit(N) (or zero)."""
    sv = np.linalg.svd(Kd, compute_uv=False)
    if sv[0] < 1e-10: return "zero"
    if sv[1] > 1e-9: return "inexact"
    U, s, Vh = np.linalg.svd(Kd)
    return "exact" if rk(U[:, 0]) in orbN else "wrong-ray"

strange = [np.linalg.matrix_power(X1, a) @ np.linalg.matrix_power(Z1, b) @ (np.array([0, 1, -1])/np.sqrt(2)) for a in range(3) for b in range(3)]
def power6(psi):
    v = psi
    for _ in range(5): v = np.kron(v, psi)
    return v
S6 = [power6(s) for s in strange]

results = {}
for name, tree, acc in (("A", tree_A, acc_A), ("B", tree_B, acc_B)):
    E = np.zeros((D, D), complex); H = 0; Sp = np.zeros(9)
    rejected_exact = []
    sector_HS = {}
    for p in range(3):
        for q in range(3):
            if (p, q) == (0, 0): continue
            if q == 0: C1, k = np.eye(3), p
            else:
                u = (-p * pow(q, -1, 3)) % 3; C1, k = F @ np.linalg.matrix_power(Dg, u), (-q) % 3
            C6 = kron6(C1); P = Psec(p, q)
            assert np.allclose(C6 @ P @ C6.conj().T, Psec(k, 0))
            Ve = Venc(k)
            hs = [0.0, 0.0]
            for (i, j, m) in itertools.product(range(3), repeat=3):
                Mrec = tree(i, j, m)
                K = Mrec @ Ve.conj().T @ C6 @ P
                status = is_exact(K @ Dk.T)
                h = np.trace(K @ Psym @ K.conj().T).real/28
                if (i, j, m) in acc(k):
                    assert status == "exact", (name, p, q, (i, j, m), status)
                    E += K.conj().T @ K; H += h; hs[0] += h
                    pr = [np.linalg.norm(K @ v)**2 for v in S6]; Sp += pr; hs[1] += pr[0]
                elif status == "exact" and h > 1e-12:
                    rejected_exact.append(((p, q), (i, j, m), h))
            sector_HS[(p, q)] = hs
    ev = np.linalg.eigvalsh(E)
    print(f"Circuit {name}: instrument max eigenvalue {ev.max():.12f} (<=1), min {ev.min():.1e}")
    print(f"  H = {H:.15f}   Strange p on 9 translates: {np.round(Sp, 12)}")
    for pq, (h, s) in sorted(sector_HS.items()):
        Iv = s*27*192; Iw = (h*27*1680 - 3*Iv)/2
        print(f"  sector {pq}: Haar {Fraction(h).limit_denominator(2000)}  Strange {Fraction(s).limit_denominator(2000)}  (I_v, I_w) = ({Iv:.6f}, {Iw:.6f})")
    print(f"  rejected records that are nevertheless exact with positive Haar weight: {len(rejected_exact)}")
    results[name] = (H, Sp[0], E)
    # positivity
    rng = np.random.default_rng(11)
    pm = min(np.vdot(power6(v), E @ power6(v)).real for v in [(lambda z: z/np.linalg.norm(z))(rng.normal(size=3)+1j*rng.normal(size=3)) for _ in range(500)])
    stabs = [np.eye(3)[j] for j in range(3)] + [np.array([1, w**a, w**b])/np.sqrt(3) for a in range(3) for b in range(3)]
    near = min(np.vdot(power6(v), E @ power6(v)).real for v in [(lambda z: z/np.linalg.norm(z))(s + 1e-2*(rng.normal(size=3)+1j*rng.normal(size=3))) for s in stabs for _ in range(10)])
    onstab = max(abs(np.vdot(power6(s), E @ power6(s))) for s in stabs)
    print(f"  min success on 500 Haar samples {pm:.4e}; min within 1e-2 of stabilizers {near:.3e}; max on stabilizers {onstab:.1e}")
H_A, S_A, _ = results["A"]; H_B, S_B, _ = results["B"]
print("A =", Fraction(H_A).limit_denominator(1000), Fraction(S_A).limit_denominator(1000),
      " B =", Fraction(H_B).limit_denominator(1000), Fraction(S_B).limit_denominator(1000))
print("35H+16S at A, B:", 35*H_A + 16*S_A, 35*H_B + 16*S_B)

# Prakash two-copy filter: measure Z(x)Z sum, accept sum 0, logical x1 -> (f0^2, f1 f2, f1 f2)
def prakash(psi):
    v = np.kron(psi, psi)
    out = np.array([v[0*3+0], v[1*3+2], v[2*3+1]])   # words 00, 12, 21 (sum 0); logical label = x1
    return out
print("Prakash filter (two copies): success and output on the nine Strange translates")
for (a, b), s in zip(itertools.product(range(3), repeat=2), strange):
    o = prakash(s); pr = np.linalg.norm(o)**2
    onN = pr > 1e-12 and abs(abs(np.vdot(N, o/np.linalg.norm(o))) - 1) < 1e-9
    inorb = pr > 1e-12 and rk(o/np.linalg.norm(o)) in orbN
    print(f"  s_{a}{b}: p = {pr:.4f}  output == N: {onN}  output in Clifford orbit of N: {inorb}  output ray {np.round(o/np.linalg.norm(o), 3) if pr > 1e-12 else '-'}")
g = np.array([0.6, 0.5+0.3j, -0.4+0.2j]); g /= np.linalg.norm(g)
o = prakash(g); print("  generic input output ray:", np.round(o/np.linalg.norm(o), 4), " in orbit(N):", rk(o/np.linalg.norm(o)) in orbN)
print("  three attempts on s_00:", 1 - (1 - np.linalg.norm(prakash(strange[0]))**2)**3)
