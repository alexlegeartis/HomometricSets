"""Exact operations on L intersected with the nonnegative orthant.

An X is the sorted tuple of primitive extreme rays of a cone. Each row has
K coordinates. A map over X is stored as its values Y on those rows in
that order. Only cones that meet the strictly positive orthant are kept.
"""

from functools import cache
import os

K = int(os.environ["WEIGHT"])
if K not in (6, 7, 8) or not __debug__:
    raise RuntimeError("Set WEIGHT to 6, 7 or 8 and enable assertions")

from itertools import combinations, product
from math import gcd

D = tuple(tuple((a + s * i) % K for i in range(K)) for a in range(K) for s in (1, -1))
EYE = tuple(tuple(int(i == j) for j in range(K)) for i in range(K))
ARCS = tuple(
    tuple(int((i - start) % K < size) for i in range(K))
    for start in range(K)
    for size in range(1, K)
)


def act(x, p):
    return tuple(x[i] for i in p)


def actm(M, p):
    return tuple(act(x, p) for x in M)


def canon(M):
    """Use one common relabelling on all rows."""
    return min(actm(M, p) for p in D)


@cache
def orbit(X):
    return sorted({tuple(sorted(actm(X, p))) for p in D})


def displays(X, Y):
    """All source displays, with target reduced modulo the dihedral group."""
    for p in D:
        Z = actm(X, p)
        order = sorted(range(len(Z)), key=Z.__getitem__)
        yield act(Z, order), canon(act(Y, order))


def canonpair(X, Y):
    return min(*displays(X, Y), *displays(Y, X))


def primitive(x):
    d = gcd(*x)
    if d == 0:  # Redundant equation after row reduction.
        return tuple(x)
    return tuple(a // d for a in x)


def dot(x, y):
    return sum(i * j for i, j in zip(x, y))


@cache
def ker(M):
    """Rational nullspace with integral rows, via fraction-free elimination."""
    B = list(M)
    piv = []
    for j in range(K):
        k = len(piv)
        nz = next((i for i in range(k, len(B)) if B[i][j]), None)
        if nz is None:
            continue
        B[nz], B[k] = B[k], B[nz]
        if B[k][j] < 0:
            B[k] = tuple(-a for a in B[k])
        p = B[k]
        for i, v in enumerate(B):
            if k != i and v[j]:
                B[i] = primitive([a * p[j] - b * v[j] for a, b in zip(v, p)])
        piv.append(j)
    basis = []
    for j in range(K):
        if j in piv:
            continue
        z = [0] * K
        z[j] = 1
        for v, p in zip(B, piv):
            coeff = -z[j] * v[j]
            z = [a * v[p] for a in z]
            z[p] = coeff
        assert all(dot(x, z) == 0 for x in M)
        basis.append(primitive(z))
    return tuple(basis)


def dim(X):
    return K - len(ker(X))


@cache
def support(x):
    return sum((a > 0) << i for i, a in enumerate(x))


def covers(R):
    return bool(R) and all(any(col) for col in zip(*R))


def section(R, f):
    """Keep the minimal supports among all old zeroes and sign crossings.
    This version uses no adjacency test, in contrast to the C++ routine.
    """
    pairs = [(x, dot(x, f)) for x in R]
    candidates = {x for x, v in pairs if v == 0}
    for x, a in pairs:
        if a <= 0:
            continue
        for y, b in pairs:
            if b < 0:
                candidates.add(primitive([a * j - b * i for i, j in zip(x, y)]))
    if not covers(candidates):
        return ()
    masks = {support(x) for x in candidates}
    return tuple(
        sorted(
            x
            for x in candidates
            if not any(m != support(x) and m & ~support(x) == 0 for m in masks)
        )
    )


def restrict(X, rows):
    for f in rows:
        X = section(X, f)
        if not X:
            break
    return X


@cache
def lookup(R):
    return {tuple(dot(v, r) for r in R): v for v in ARCS}


@cache
def lift(R, V):
    """Recover 0/1 linear expressions for the target gaps on R."""
    lut = lookup(R)
    return tuple(lut[v] for v in zip(*V))


def evalh(R, L):
    return tuple(tuple(dot(v, r) for v in L) for r in R)


def det(M):
    if len(M) == 1:
        return M[0][0]
    return sum(
        (-1) ** j * v * det(tuple(row[:j] + row[j + 1 :] for row in M[1:]))
        for j, v in enumerate(M[0])
        if v
    )


def cells(X):
    """Pull the first ray recursively over the facets not containing it."""
    if dim(X) == len(X):
        yield X
        return
    root = X[0]
    faces = {tuple(v for v in X if not v[j]) for j in range(K) if root[j]}
    for F in sorted(faces):
        if F and dim(F) == dim(X) - 1:
            for S in cells(F):
                yield (root,) + S


def triang(X):
    """Open faces of the triangulation meeting the positive orthant."""
    if dim(X) == len(X):
        yield X
        return
    pieces = set()
    for S in cells(X):
        assert len(S) == dim(S) == dim(X)
        for k in range(1, len(S) + 1):
            for R in combinations(S, k):
                if covers(R):
                    pieces.add(tuple(sorted(R)))
    assert pieces
    yield from sorted(pieces)


def index(S):
    return gcd(*(det(M) for M in combinations(zip(*S), len(S))))


def shifts(S):
    """Degrees of integer points in the parallelepiped with 0 < lambda <= 1."""
    q = index(S)
    assert q > 0
    N = 0
    for a in product(range(1, q + 1), repeat=len(S)):
        u = [dot(a, col) for col in zip(*S)]
        if all(x % q == 0 for x in u):
            N += 1
            yield sum(u) // q
    assert N == q
