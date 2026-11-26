"""Exact endpoint circuits. All amplitudes are polynomials over Z[omega]."""

from fractions import Fraction
from itertools import product
from math import factorial, prod

TRITS = range(3)
ROOTS = ((1, 0), (0, 1), (-1, -1))
EXPECTED = {
    "haar": (18, Fraction(2, 5), Fraction(1, 2)),
    "strange": (16, Fraction(22, 63), Fraction(11, 18)),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def add_root(polynomial, counts, exponent):
    a, b = polynomial.get(counts, (0, 0))
    da, db = ROOTS[exponent % 3]
    value = a + da, b + db
    if value != (0, 0):
        polynomial[counts] = value
    else:
        polynomial.pop(counts, None)


def scaled(polynomial, phase, factor=1):
    result = {}
    for monomial, (a, b) in polynomial.items():
        for _ in range(phase):
            a, b = -b, a - b
        result[monomial] = factor * a, factor * b
    return result


def norm(pair):
    a, b = pair
    return a*a - a*b + b*b


def relative_root(target, reference, factor):
    return next((e for e in TRITS if scaled(reference, e, factor) == target), None)


def ray_pattern(rows):
    """Use one common target direction for all input monomial coefficients."""
    live = [i for i, row in enumerate(rows) if row]
    if len(live) == 2:
        small, other = live
        phase = relative_root(rows[other], rows[small], 1)
        if phase is not None:
            return f"two(s={small},o={other},e={phase})"
    if len(live) == 3:
        for big in TRITS:
            small, other = (big + 1) % 3, (big + 2) % 3
            e = relative_root(rows[other], rows[small], 1)
            f = relative_root(rows[big], rows[small], -2)
            if e is not None and f is not None:
                return f"three(s={small},o={other},l={big},e={e},f={f})"
    return None


def branch(protocol, frequency, i, j, m):
    """Return three unnormalized degree-six output polynomials and norm denominator."""
    rows = [{}, {}, {}]
    for a, b, c, d in product(TRITS, repeat=4):
        phase = 0
        if protocol == "haar":
            if d != i or (b + (c if i else -c)) % 3 != j:
                continue
            if (c if i == j else a + c) % 3 != m:
                continue
            out = a if i == j else c
        else:
            if (a-b+c) % 3 != i:
                continue
            if i == 0:
                if b != j or (c + (0 if j else d)) % 3 != m:
                    continue
                out = d
            else:
                phase = j*c + m*(b if j else d)
                out = d if j else b
        word = (0, a, b, c, d, (-a-b-c-d) % 3)
        for t in TRITS:
            shifted = tuple((x+t) % 3 for x in word)
            counts = tuple(shifted.count(q) for q in TRITS)
            add_root(rows[out], counts, phase+frequency*t)
    return rows, (27 if protocol == "strange" and i else 3)


def fixed_tree(protocol, frequency):
    v, w = {}, {}
    for t in TRITS:
        add_root(v, tuple(0 if q == t else 3 for q in TRITS), frequency*t)
        add_root(w, tuple(4 if q == t else 1 for q in TRITS), frequency*t)
    coverage = {}
    accepted = {}
    haar, strange = Fraction(0), Fraction(0)
    for record in product(TRITS, repeat=3):
        rows, denominator = branch(protocol, frequency, *record)
        ray = ray_pattern(rows)
        if ray is None:
            continue
        accepted[record] = ray
        for row in rows:
            for mode, polynomial in (("V",v), ("W",w)):
                if any(scaled(polynomial,e,c) == row for e in TRITS for c in (-3,-2,-1,1,2,3)):
                    coverage.setdefault(mode,record)
            value_at_strange = [0,0]
            for m, coeff in row.items():
                if m[0] == 0:
                    sign = (-1)**m[2]
                    value_at_strange[0] += sign * coeff[0]
                    value_at_strange[1] += sign * coeff[1]
                haar += Fraction(2*prod(factorial(t) for t in m)*norm(coeff),
                                 denominator*factorial(8))
            strange += Fraction(norm(value_at_strange), denominator*64)
    require(set(coverage) == {"V","W"}, "The endpoint lacks a pure V or W witness.")
    require((len(accepted),8*haar,8*strange) == EXPECTED[protocol], "Incorrect endpoint.")
    return accepted, coverage, haar, strange


def receipt():
    lines = ["protocol\tfrequency\trecord\tcorrectable_ray"]
    for protocol in EXPECTED:
        for frequency in (1,2):
            accepted, _, _, _ = fixed_tree(protocol, frequency)
            for record, ray in accepted.items():
                lines.append(f"{protocol}\t{frequency}\t{''.join(map(str,record))}\t{ray}")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    print(receipt(), end="")
