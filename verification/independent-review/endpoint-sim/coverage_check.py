"""Check B's coverage records: in q=0 sectors, records 001 and 010 carry pure W_k and pure V_k."""
import numpy as np
src = open('endpoint_sim.py').read().split("results = {}")[0]
ns = {}; exec(src, ns)
w = np.exp(2j*np.pi/3); rng = np.random.default_rng(5)
for k in (1, 2):
    Ve, P = ns['Venc'](k), ns['Psec'](k, 0)
    for rec in [(0, 0, 1), (0, 1, 0)]:
        M = ns['tree_B'](*rec); ratios = []
        for _ in range(5):
            f = rng.normal(size=3) + 1j*rng.normal(size=3)
            V = sum(w**(k*t) * f[(t+1) % 3]**3 * f[(t-1) % 3]**3 for t in range(3))
            W = f[0]*f[1]*f[2]*sum(w**(k*t) * f[t]**3 for t in range(3))
            out = np.linalg.norm(M @ Ve.conj().T @ P @ ns['power6'](f))
            ratios.append((out/abs(W), out/abs(V)))
        r = np.array(ratios)
        print(f"k={k} record {rec}: |out|/|W| spread {np.ptp(r[:,0]):.1e} (value {r[0,0]:.4f}); |out|/|V| spread {np.ptp(r[:,1]):.1e}")
