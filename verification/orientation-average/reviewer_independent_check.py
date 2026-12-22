"""Independent referee checks (own conventions; does not import the authors' script).
Decoded canonical sector on 4 qutrits, explicit Pauli eigenprojectors, random adaptive trees,
own Norrell test via c^3 pattern of Weyl expectations, Clifford averaging on the full input."""
import itertools, math, sys
import numpy as np
rng = np.random.default_rng(7)
om = np.exp(2j*np.pi/3)

# ---------------- single-qutrit Clifford group (mod phase)
Fm = np.array([[om**(x*y) for x in range(3)] for y in range(3)])/np.sqrt(3)
Dm = np.diag([om**(x*x) for x in range(3)])
Xm = np.roll(np.eye(3), 1, axis=0); Zm = np.diag([om**x for x in range(3)])
def same(U, V): return abs(abs(np.trace(U.conj().T@V))-3) < 1e-8
G = [np.eye(3, dtype=complex)]; fr = list(G)
while fr:
    nw = []
    for U in fr:
        for g in (Fm, Dm, Xm, Zm):
            V = g@U
            if not any(same(V, W) for W in G): G.append(V); nw.append(V)
    fr = nw
assert len(G) == 216

# ---------------- (1) monomial formulas
def Vk(f, k): return sum(om**(k*t)*f[..., (t+1)%3]**3*f[..., (t-1)%3]**3 for t in range(3))
def Wk(f, k): return f[..., 0]*f[..., 1]*f[..., 2]*sum(om**(k*t)*f[..., t]**3 for t in range(3))
def Uk(f, k): return sum(om**(k*t)*f[..., t]**6 for t in range(3))
err = 0
for a in (1, 2):
    for b in range(3):
        for al in range(3):
            for be in range(3):
                lam = np.exp(2j*np.pi*rng.random())
                f = rng.normal(size=3)+1j*rng.normal(size=3)
                Mf = np.array([lam*om**(al*x*x+be*x)*f[(a*x+b)%3] for x in range(3)])
                for k in (1, 2):
                    ka = (k*a) % 3
                    err = max(err, abs(Vk(Mf, k)-lam**6*om**(-k*a*b)*Vk(f, ka)),
                              abs(Wk(Mf, k)-lam**6*om**(2*al-k*a*b)*Wk(f, ka)),
                              abs(Uk(Mf, k)-lam**6*om**(-k*a*b)*Uk(f, ka)))
print("monomial formula max error", err)

# ---------------- sector rotations (paper: C = F D^{-p/q}, k=-q)
def rot(p, q):
    if q == 0: return np.eye(3, dtype=complex), p
    e = (-p*pow(q, -1, 3)) % 3
    return Fm@np.linalg.matrix_power(Dm, e), (-q) % 3
SECT = [(p, q) for p in range(3) for q in range(3) if (p, q) != (0, 0)]

# ---------------- decoded sector
WORDS = list(itertools.product(range(3), repeat=4))  # (a,b,c,d), index a*27+b*9+c*3+d
def full(wd): return (0,)+tuple(wd)+((-sum(wd)) % 3,)
def modes(k):
    u = np.zeros(81, complex); v = np.zeros(81, complex); w = np.zeros(81, complex)
    for i, wd in enumerate(WORDS):
        fw = full(wd); n = [fw.count(l) for l in range(3)]
        if max(n) == 6: u[i] = 1
        elif sorted(n) == [0, 3, 3]: m = n.index(0); v[i] = om**(-k*m)
        elif max(n) == 4: m = n.index(4); w[i] = om**(-k*m)
    return u, v, w
MODES = {k: modes(k) for k in (1, 2)}
def decoded(f, k):
    """f: (N,3); returns (N,81) = Eq.(orbit)."""
    out = np.zeros((f.shape[0], 81), complex)
    for i, wd in enumerate(WORDS):
        fw = full(wd)
        out[:, i] = sum(om**(k*t)*np.prod([f[:, (x+t) % 3] for x in fw], axis=0) for t in range(3))/np.sqrt(3)
    return out
f = rng.normal(size=(5, 3))+1j*rng.normal(size=(5, 3)); f /= np.linalg.norm(f, axis=1)[:, None]
for k in (1, 2):
    u, v, w = MODES[k]
    pred = (np.outer(Uk(f, k), u)+np.outer(Vk(f, k), v)+np.outer(Wk(f, k), w))/np.sqrt(3)
    print("Eq.(modes) consistency k=%d" % k, np.abs(decoded(f, k)-pred).max())

# ---------------- 4-qutrit centered Weyls
Y = np.array(WORDS)
def weyl(x, z):
    """return (perm, phase): (D|y>) = phase[y] |perm[y]>"""
    x = np.array(x); z = np.array(z)
    ph = om**((2*np.dot(x, z) + Y@z) % 3)
    tgt = (Y+x) % 3
    perm = tgt@np.array([27, 9, 3, 1])
    return perm, ph
def weyl_mat(x, z):
    perm, ph = weyl(x, z); M = np.zeros((81, 81), complex); M[perm, np.arange(81)] = ph; return M
ALLG = list(itertools.product(range(3), repeat=8))
ALLPERM = np.zeros((6561, 81), int); ALLPH = np.zeros((6561, 81), complex)
for gi, g in enumerate(ALLG):
    ALLPERM[gi], ALLPH[gi] = weyl(g[:4], g[4:])
def symp(g, h): return (sum(g[i]*h[4+i]-g[4+i]*h[i] for i in range(4))) % 3
def eigproj(g, l):
    x, z = np.array(g[:4]), np.array(g[4:])
    return sum(om**(-l*m)*weyl_mat((m*x) % 3, (m*z) % 3) for m in range(3))/3
def expvals(phi):
    """<phi|D_g|phi> for all g."""
    Dphi = np.zeros((6561, 81), complex)
    np.put_along_axis(Dphi, ALLPERM, ALLPH*phi[None, :], axis=1)
    return Dphi@phi.conj()
def norrell_like(phi):
    n2 = np.vdot(phi, phi).real
    e = expvals(phi)/n2
    mods = np.abs(e)
    if not np.all((mods < 1e-7) | (abs(mods-0.5) < 1e-7) | (abs(mods-1) < 1e-7)): return False
    half = abs(mods-0.5) < 1e-7
    if half.sum() != 216: return False
    c3 = (e[half]**3).real
    return (np.sum(abs(c3-0.125) < 1e-6) == 162) and (np.sum(abs(c3+0.125) < 1e-6) == 54)

def span_dim(gs):
    M = np.array(gs) % 3
    # rank over F3
    M = M.copy(); r = 0
    for c in range(8):
        piv = [i for i in range(r, len(M)) if M[i, c] % 3]
        if not piv: continue
        M[[r, piv[0]]] = M[[piv[0], r]]; M[r] = (M[r]*pow(int(M[r, c]), -1, 3)) % 3
        for i in range(len(M)):
            if i != r and M[i, c]: M[i] = (M[i]-M[i, c]*M[r]) % 3
        r += 1
    return r

def leaf_ok(P, k):
    u, v, w = MODES[k]
    if np.linalg.norm(P@u) > 1e-9: return None
    a, b = P@v, P@w
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    if na < 1e-9 and nb < 1e-9: return None
    if na > 1e-9 and nb > 1e-9 and abs(abs(np.vdot(a, b))-na*nb) > 1e-7: return None
    phi = a if na > 1e-9 else b
    if not norrell_like(phi): return None
    return na**2/20, nb**2/30

def random_tree(k, choose=None):
    """random adaptive tree of 3 commuting independent Paulis; returns list of (P_leaf, accepted?, a, b)."""
    leaves = []
    def rec(P, gs, depth):
        if depth == 3:
            r = leaf_ok(P, k)
            leaves.append((P, r)); return
        while True:
            g = ALLG[rng.integers(1, 6561)] if choose is None else choose(gs, depth)
            if all(symp(g, h) == 0 for h in gs) and span_dim(gs+[g]) == len(gs)+1: break
        for l in range(3):
            Pl = eigproj(g, l)@P
            rec(Pl, gs+[g], depth+1)
    rec(np.eye(81, dtype=complex), [], 0)
    return leaves

def tree_ab(leaves):
    a = sum(r[0] for P, r in leaves if r); b = sum(r[1] for P, r in leaves if r)
    return a, b

# ---------------- validate with protocol A's tree (diagonal measurements)
def zg(s): return (0, 0, 0, 0)+tuple(x % 3 for x in s)
def A_tree(k):
    leaves = []
    # i = d ; j = b-c (i=0) or b+c ; h = c (i=j) or a+c
    Pi = {i: eigproj(zg((0, 0, 0, 1)), i) for i in range(3)}
    for i in range(3):
        gj = zg((0, 1, -1, 0)) if i == 0 else zg((0, 1, 1, 0))
        for j in range(3):
            Pj = eigproj(gj, j)@Pi[i]
            gh = zg((0, 0, 1, 0)) if i == j else zg((1, 0, 1, 0))
            for h in range(3):
                P = eigproj(gh, h)@Pj
                leaves.append((P, leaf_ok(P, k)))
    return leaves
for k in (1, 2):
    L = A_tree(k); print("protocol A tree k=%d: accepted %d, (a,b) =" % (k, sum(1 for _, r in L if r)), tree_ab(L))

# ---------------- protocol B tree (paper Sec. V D), all compatible leaves accepted by my own test
def xg(x): return tuple(t % 3 for t in x)+(0, 0, 0, 0)
def B_tree(k):
    sg = 1 if k == 1 else -1
    leaves = []
    gi = zg((1, -1, 1, 0))
    for i in range(3):
        Pi = eigproj(gi, i)
        if i == 0:
            for j in range(3):
                Pj = eigproj(zg((0, 1, 0, 0)), j)@Pi
                gm = zg((0, 0, 1, 1)) if j == 0 else zg((0, 0, 1, 0))
                for m in range(3):
                    P = eigproj(gm, m)@Pj; leaves.append((P, leaf_ok(P, k), (i, j, m)))
        else:
            for j in range(3):
                Pj = eigproj(xg((2, 0, 1, 0)), (sg*j) % 3)@Pi
                gm = xg((0, 0, 0, 1)) if j == 0 else xg((1, 1, 0, 0))
                for m in range(3):
                    P = eigproj(gm, (sg*m) % 3)@Pj; leaves.append((P, leaf_ok(P, k), (i, j, m)))
    return leaves
paperB = set(tuple(int(c) for c in s) for s in "001 002 010 011 020 022 100 111 112 120 122 200 211 212 220 222".split())
for k in (1, 2):
    L = B_tree(k)
    acc = set(r for P, ok, r in L if ok)
    print("protocol B tree k=%d: accepted %d, equals paper list: %s, (a,b) =" % (k, len(acc), acc == paperB),
          tuple(float(t) for t in tree_ab([(P, ok) for P, ok, r in L])))

# ---------------- six-copy level: non-covariant protocol, Clifford average vs x v + y w
def haar(n):
    z = rng.normal(size=(n, 3))+1j*rng.normal(size=(n, 3)); return z/np.linalg.norm(z, axis=1)[:, None]
def vw(psi):
    v = np.zeros(len(psi)); w = np.zeros(len(psi))
    for p, q in SECT:
        C, k = rot(p, q); f = psi@C.T
        v += 20/3*np.abs(Vk(f, k))**2; w += 10*np.abs(Wk(f, k))**2
    return v, w
def p_proto(proto, psi):
    tot = np.zeros(len(psi))
    for (p, q), (k, Ps) in zip(SECT, proto):
        C, kk = rot(p, q); assert kk == k
        phi = decoded(psi@C.T, k)
        for P in Ps: tot += np.linalg.norm(phi@P.T, axis=1)**2
    return tot
def proto_ab(proto):
    ab = []
    for k, Ps in proto:
        u, v, w = MODES[k]
        ab.append((sum(np.linalg.norm(P@v)**2 for P in Ps)/20, sum(np.linalg.norm(P@w)**2 for P in Ps)/30))
    return np.array(ab)
if "--six" in sys.argv:
    TREES = {}
    for k in (1, 2):
        TREES['A', k] = [P for P, r in A_tree(k) if r]
        TREES['B', k] = [P for P, ok, r in B_tree(k) if ok]
    psi = haar(30)
    vv, ww = vw(psi)
    pA_, pBb = 0.6*vv+0.8*ww, 11/15*vv+22/45*ww
    protoB = [(rot(p, q)[1], TREES['B', rot(p, q)[1]]) for p, q in SECT]
    pB = p_proto(protoB, psi)
    print("p_B - max(p_A,p_Bbar): max %.4g at 30 random inputs" % (pB-np.maximum(pA_, pBb)).max())
    # near Hesse states, where Bbar wins
    s = np.array([0, 1, -1])/np.sqrt(2)
    near = s[None, :]+0.15*(rng.normal(size=(300, 3))+1j*rng.normal(size=(300, 3)))
    near /= np.linalg.norm(near, axis=1)[:, None]
    v2, w2 = vw(near); pB2 = p_proto(protoB, near); m2 = np.maximum(0.6*v2+0.8*w2, 11/15*v2+22/45*w2)
    print("near s: max (p_B - max)/max = %.4g; count exceeding %d/300" % (((pB2-m2)/m2).max(), (pB2 > m2+1e-12).sum()))
    # non-covariant mixtures: per-sector random choice of tree, random subsets of accepted leaves, random trees
    for trial in range(3):
        proto = []
        for p, q in SECT:
            k = rot(p, q)[1]
            c = rng.integers(3)
            if c == 0: Ps = TREES['A', k]
            elif c == 1: Ps = TREES['B', k]
            else:
                L = random_tree(k); Ps = [P for P, r in L if r]
                if not Ps: Ps = TREES['B', k]
            keep = rng.random(len(Ps)) < 0.8
            proto.append((k, [P for P, kp in zip(Ps, keep) if kp]))
        ab = proto_ab(proto); x, y = ab.mean(axis=0)
        ps = psi[:6]
        pbar = np.mean([p_proto(proto, ps@U.T) for U in G], axis=0)
        v6, w6 = vw(ps)
        pt = p_proto(proto, ps)
        print("trial %d: per-sector (a,b) min/max %s; x=%.4f y=%.4f; |pbar-(xv+yw)| max %.2e; pbar<=max(pA,pBbar): %s; p itself deviates from pbar by %.3f"
              % (trial, np.round([ab.min(0), ab.max(0)], 3).tolist(), x, y, np.abs(pbar-(x*v6+y*w6)).max(),
                 bool(np.all(pbar <= np.maximum(0.6*v6+0.8*w6, 11/15*v6+22/45*w6)+1e-12)), np.abs(pt-pbar).max()/pbar.max()))
