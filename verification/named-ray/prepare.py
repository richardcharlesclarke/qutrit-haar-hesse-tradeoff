"""Convert every ordered geometric seed into its independent checks and allowed syndromes."""
from itertools import product
from pathlib import Path
from collections import Counter
import sys
import numpy as np

def row_basis(matrix):
    a = matrix.copy() % 3
    r = 0
    for j in range(a.shape[1]):
        pivots = np.flatnonzero(a[r:, j])
        if not len(pivots):
            continue
        i = r + pivots[0]
        a[[i, r]] = a[[r, i]]
        a[r] = (a[r] * a[r, j]) % 3
        coeff = a[:, j].copy()
        coeff[r] = 0
        a = (a - coeff[:, None] * a[r]) % 3
        r += 1
    return a[:r]

def encode(digits):
    return sum(int(v)*3**i for i, v in enumerate(digits))

directions = np.array([[1,0], [0,1], [1,1], [1,2]])
count=Counter()
with Path(sys.argv[2]).open('w') as out:
    for line in Path(sys.argv[1]).read_text().splitlines():
        words = [[int(v)//3**i%3 for i in range(6)] for v in line.split()]
        generators = (np.array(words)[:,:,None] * directions[:,None,:]).reshape(4,12)%3
        basis = row_basis(generators)
        r = len(basis)
        # Least-significant ternary coefficient multiplies the first basis element.
        coeffs = np.array(list(product(range(3),repeat=r)))
        coordinates = {tuple(v):c for v,c in zip(coeffs@basis%3,coeffs)}
        checks = np.array([coordinates[tuple(v)] for v in generators])
        chars = coeffs[np.all((coeffs@checks.T)%3!=0,axis=1)]
        count[r,bool(len(chars))]+=1
        if not len(chars):
            continue
        assert r in (3,4)
        gen_ids = [729*encode(b[::2])+encode(b[1::2]) for b in basis]
        print(r,*gen_ids,len(chars),*[encode(c) for c in chars],file=out)
print('seed rank and compatibility:',dict(sorted(count.items())))
