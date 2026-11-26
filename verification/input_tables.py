"""Re-derive the second search's input columns and check exact Clifford closure."""
from itertools import combinations, product
from pathlib import Path

from endpoints import ROOTS, require

BASE = Path(__file__).resolve().parent
ZERO = (0,0)


def read_rows(name):
    table = []
    for line in (BASE/name).read_text().splitlines():
        a,b,c,d,e,f = map(int, line.split())
        table.append(((a,b), (c,d), (e,f)))
    return table


def multiply(left, right):
    a,b = left
    c,d = right
    return a*c-b*d, a*d+b*c-b*d


def proportional(first, second):
    return (any(x != ZERO for x in first) and any(x != ZERO for x in second)
            and all(multiply(first[i], second[j]) == multiply(first[j], second[i])
                    for i,j in combinations(range(3),2)))


def fourier(ray):
    result = []
    for y in range(3):
        terms = [multiply(ROOTS[(x*y)%3], v) for x,v in enumerate(ray)]
        result.append(tuple(map(sum,zip(*terms))))
    return tuple(result)  # overall sqrt(3) has no effect on the ray


def check():
    monomials = [(6,0,0),(3,3,0),(4,1,1)]
    direct = []
    for coords in product(range(3),repeat=4):
        representative = (*coords, -sum(coords)%3, 0)
        row = [[0,0] for _ in monomials]
        for shift in range(3):
            word = [(x+shift)%3 for x in representative]
            monomial = tuple(word.count(i) for i in range(3))
            if monomial in monomials:
                entry = row[monomials.index(monomial)]
                for i in range(2):
                    entry[i] += ROOTS[shift][i]
        direct.append(tuple(tuple(x) for x in row))
    require(direct == read_rows("columns.txt"), "Independently expanded columns disagree.")
    rays = read_rows("rays.txt")
    require(len(rays)==36, "Wrong ray table length.")
    require(not any(proportional(a,b) for a,b in combinations(rays,2)), "Repeated ray.")
    target = ((0,0),(1,0),(1,0))
    next_indices = [i for i,r in enumerate(rays) if proportional(target,r)]
    require(len(next_indices)==1, "Missing target.")
    seen = set(next_indices)
    while next_indices:
        ray = rays[next_indices.pop()]
        images = [
            (ray[2],ray[0],ray[1]),
            tuple(multiply(x,ROOTS[i]) for i,x in enumerate(ray)),
            fourier(ray),
            (ray[0], ray[1], multiply(ray[2],ROOTS[1])),
        ]
        for image in images:
            indices = [i for i,r in enumerate(rays) if proportional(r,image)]
            require(len(indices)==1, "Table not closed under a Clifford generator.")
            if indices[0] not in seen:
                next_indices.append(indices[0])
                seen.add(indices[0])
    require(len(seen)==36,"An input ray was outside the generated Clifford orbit.")
