"""Independent check of the named-Strange certificate (Claude review, 2026-12-08).
Shares only seeds.txt (seed check spaces + permitted characters) with the packet.
Own linear algebra, own completion enumeration, own Weyl tables from 3x3 matrices,
generic random probe vectors instead of the packet's two fixed probes, floating point."""
import sys, itertools, numpy as np
from multiprocessing import Pool
w = np.exp(2j*np.pi/3)
def D(x, z):
    M = np.zeros((3,3), complex)
    for j in range(3): M[(j+x)%3, j] = w**((2*x*z + z*j) % 3)
    return M
DM = np.array([[D(x,z) for z in range(3)] for x in range(3)])           # [x][z]
for x in range(3):
    for z in range(3):
        assert np.allclose(DM[x,z]@DM[x,z], DM[(2*x)%3,(2*z)%3])        # centred: D^2 = D_{2x,2z}
X, Z = DM[1,0], DM[0,1]
s0 = np.array([0,1,-1])/np.sqrt(2)
strange = [np.linalg.matrix_power(X,a)@np.linalg.matrix_power(Z,b)@s0 for a in range(3) for b in range(3)]
rng = np.random.default_rng(20261208)
probes = [rng.normal(size=3)+1j*rng.normal(size=3) for _ in range(3)]
probes = [v/np.linalg.norm(v) for v in probes]
vecs = strange + probes                                                 # 0..8 translates, 9..11 probes
def tab(i, j):                                                          # <v_i|D_{x,z}|v_j>, shape 3x3
    return np.einsum('a,xzab,b->xz', vecs[i].conj(), DM, vecs[j])
pairs = [(i,i) for i in range(9)] + [(0,9),(0,10),(0,11),(9,9),(10,10),(11,11),(9,10)]
TAB = np.array([tab(i,j) for i,j in pairs])                             # 16 x 3 x 3
coef = np.array(list(itertools.product(range(3), repeat=5)))[:, ::-1]   # index l -> digits, least significant first
CH = w**(-(coef@coef.T) % 3)                                            # CH[l, c] = omega^{-l.c}
def sympl(u, v):
    return int((u[0::2]@v[1::2] - u[1::2]@v[0::2]) % 3)
def rank3(rows):
    a = np.array(rows) % 3; r = 0
    for j in range(a.shape[1]):
        p = [i for i in range(r, len(a)) if a[i,j]]
        if not p: continue
        a[[r,p[0]]] = a[[p[0],r]]; a[r] = a[r]*a[r,j] % 3
        for i in range(len(a)):
            if i != r and a[i,j]: a[i] = (a[i]-a[i,j]*a[r]) % 3
        r += 1
    return r
def perp_complement(B):                                                 # vectors of B^perp independent mod B
    allv = np.array(list(itertools.product(range(3), repeat=12)))
    ok = np.ones(len(allv), bool)
    for b in B: ok &= ((allv[:,0::2]@b[1::2] - allv[:,1::2]@b[0::2]) % 3 == 0)
    cur, ext = [b for b in B], []
    for v in allv[ok]:
        if rank3(cur+[v]) > len(cur): cur.append(v); ext.append(v)
    assert len(ext) == 12-2*len(B)
    return ext
def decode(i):
    x, z = divmod(i, 729); v = np.zeros(12, int)
    for k in range(6): v[2*k], v[2*k+1] = x//3**k % 3, z//3**k % 3
    return v
def completions(B):
    ext = perp_complement(B); k = len(ext)
    pts = [np.array(c) for c in itertools.product(range(3), repeat=k) if any(c) and next(x for x in c if x) == 1]
    vec = [sum(ci*e for ci,e in zip(c,ext)) % 3 for c in pts]
    if len(B) == 4:
        assert len(vec) == 40
        return [[v] for v in vec]
    seen, out = set(), []
    for i in range(len(vec)):
        for j in range(i+1, len(vec)):
            if sympl(vec[i], vec[j]): continue
            key = frozenset(tuple(int(t) for t in (a*vec[i]+b*vec[j]) % 3) for a in range(3) for b in range(3))
            if key in seen: continue
            seen.add(key); out.append([vec[i], vec[j]])
    assert len(out) == 3640
    return out
def work(line):
    f = [int(t) for t in line.split()]; r = f[0]
    B = [decode(t) for t in f[1:1+r]]; allowed = set(f[2+r:])
    amask = np.array([(l % 3**r) in allowed for l in range(243)])
    above = generic_rank1 = exact = 0
    for extra in completions(B):
        L = np.array(B+extra)
        assert all(sympl(a,b) == 0 for a in L for b in L) and rank3(list(L)) == 5
        g = coef@L % 3                                                  # 243 x 12
        t = np.prod(TAB[:, g[:,0::2], g[:,1::2]], axis=2)               # 16 x 243: <v_i^6|D_g|v_j^6>
        val = (t@CH.T)/243                                              # val[pair, l] = <v_i^6|P_l|v_j^6>
        p9 = val[:9].real
        hi = amask & (p9[0] > 1e-12) & (9*p9[0] > p9.sum(0) + 1e-9)
        above += int(hi.sum())
        if not hi.any(): continue
        A = p9[0]
        ok = hi.copy()
        for k, d in enumerate((12,13,14)):                              # Gram dets of P s^6 against three generic probes
            ok &= np.abs(A*val[d].real - np.abs(val[9+k])**2) < 1e-9
        ok &= np.abs(val[12].real*val[13].real - np.abs(val[15])**2) < 1e-9
        generic_rank1 += int(ok.sum())
        if ok.any():                                                    # Norrell moments on every logical Weyl
            ext = perp_complement(list(L))
            good = ok.copy()
            for c in itertools.product(range(3), repeat=2):
                if not any(c): continue
                tt = (c[0]*ext[0]+c[1]*ext[1]) % 3
                gt = (g+tt) % 3
                m = (np.prod(TAB[0][gt[:,0::2], gt[:,1::2]], axis=1)@CH.T)/243
                good &= np.abs(4*np.abs(m)**2 - A**2) < 1e-9
            exact += int(good.sum())
    return above, generic_rank1, exact
if __name__ == '__main__':
    # positive control: published endpoint-A record, expect 162/15552 and all nine equal
    L = np.array([decode(t) for t in (364*729, 364, 83, 63, 29)]); g = coef@L % 3
    v = (np.prod(TAB[:9][:, g[:,0::2], g[:,1::2]], axis=2)@CH.T)/243
    print('control', np.round(v[:,82].real*15552*64/64, 6))
    lines = open(sys.argv[1]).read().splitlines()
    with Pool(8) as pool: res = pool.map(work, lines, chunksize=4)
    with open(sys.argv[2], 'w') as out:
        for ln, rr in zip(lines, res): print(ln.split()[0], *rr, file=out)
    for r in '34':
        sel = [x for ln, x in zip(lines, res) if ln[0] == r]
        print('rank', r, 'seeds', len(sel), 'above_mean', sum(x[0] for x in sel), 'generic_rank_one', sum(x[1] for x in sel), 'exact_norrell', sum(x[2] for x in sel))
