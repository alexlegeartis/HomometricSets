"""Coordinates in the column lattice modulo the circumference."""

from cones import *
from collections import Counter
import json
from itertools import accumulate


def pref(R):
    return list(zip(*(tuple(accumulate((0,) + s[:-1])) for s in R)))


def unit_coords(X, Y):
    if dim(X) < len(X):
        cols = next(
            ii
            for ii in combinations(range(len(X)), dim(X))
            if dim(act(X, ii)) == len(ii)
        )
        X, Y = act(X, cols), act(Y, cols)
    A = pref(X)
    B = pref(Y)
    T = tuple(map(sum, X))
    r = len(T) - 1
    U = sorted({tuple(x - y for x, y in zip(a, b)) for a, b in combinations(A, 2)})
    q = index(X)
    s = gcd(*(det((T,) + W) for W in combinations(zip(*X), r)))
    d = s // q
    assert q * d == s and s > 0
    W = next((W for W in combinations(U, r) if abs(det((T,) + W)) == s), None)
    if W is None:
        return None
    LL = (T,) + W
    denom = det(LL)

    def co(x):
        v = [det(LL[:i] + (x,) + LL[i + 1 :]) for i in range(len(LL))]
        assert all(a % s == 0 for a in v[1:]) and v[0] % q == 0
        return (*(a // denom for a in v[1:]), ((d * v[0]) // denom) % d)

    return r, d, tuple(map(co, A)), tuple(map(co, B))


if __name__ == "__main__":
    L = []
    for i, (X, Y) in enumerate(json.load(open(f"pairs{K}.json"))):
        form = unit_coords(tuple(map(tuple, X)), tuple(map(tuple, Y)))
        assert form is not None, (i, X)
        L.append(form)
    print(Counter(x[:2] for x in L if x))
    json.dump(L, open(f"build/rawcoords{K}.json", "w"))
