from cones import *
from fractions import Fraction as Q
import json
from pathlib import Path
from collections import defaultdict, Counter
from math import lcm


def terms(V):
    C = defaultdict(Counter)
    ind = Counter()
    for X, (m, s, w) in V.items():
        for S in triang(X):
            den = tuple(sorted(map(sum, S)))
            ind[index(S)] += 1
            for j in shifts(S):
                for size, c in w.items():
                    if c:
                        C[size][den, j] += Q(c * len(orbit(X)), 2 * K * size)
    print("indices", ind, flush=True)
    return {m: {k: a for k, a in sorted(v.items()) if a} for m, v in sorted(C.items())}


def expand(C, N):
    den = lcm(*(c.denominator for c in C.values()))
    sums = [0] * (N + 1)
    for (ds, j), c in C.items():
        assert 0 < j <= sum(ds)
        if j > N:
            continue
        row = [0] * (N + 1)
        row[j] = int(den * c)
        for d in ds:
            for i in range(d + j, N + 1):
                row[i] += row[i - d]
        for i in range(j, N + 1):
            sums[i] += row[i]
    assert all(v >= 0 and v % den == 0 for v in sums)
    return [v // den for v in sums]


def interp(x, y):
    # Lagrange basis in ascending order
    v = [Q(0)] * len(x)
    for u, a in zip(x, y):
        z = [Q(a)]
        for t in x:
            if t == u:
                continue
            z = [(r - l * t) / (u - t) for r, l in zip([0] + z, z + [0])]
        v = [a + b for a, b in zip(v, z)]
    while v and not v[-1]:
        v.pop()
    return tuple(v)


def ev(P, n):
    return sum(c * n**i for d, v in P.items() if n % d == 0 for i, c in enumerate(v))


def guess(C):
    R = {
        d: max(sum(a % d == 0 for a in ds) for ds, j in C)
        for d in range(1, 1 + max(max(ds) for ds, j in C))
    }
    D = max(R)
    primes = [1]
    for j in range(2, 2 * D + 40):
        if all(j % y for y in range(2, j)) and not R.get(j):
            primes.append(j)
            if len(primes) == 5:
                break
    print("sample factors", primes, "max ray", D)
    Xs = {d: [p * d for p in primes[:r]] for d, r in R.items() if r}
    N = max(max(v) for v in Xs.values())
    print("guess through", N)
    A = expand(C, N)
    P = {}
    for d, x in Xs.items():
        row = interp(x, [A[n] - ev(P, n) for n in x])
        if row:
            P[d] = row
    return P


def check(C, P):
    dct = Counter()
    for ds, j in C:
        dct |= Counter(ds)
    for d, row in P.items():
        dct[d] = max(dct[d], len(row))
    N = sum(d * e for d, e in dct.items())
    print("certify", len(C), len(P), N, flush=True)
    A = expand(C, N)
    for n in range(1, N + 1):
        assert A[n] == ev(P, n), (n, A[n], ev(P, n))


def certify(V, filename):
    C = terms(V)
    T = {}
    assert set(C) == {6:{2,3,4,5}, 7:{2,3,4,5,6,8}, 8:{2,3,4,5,6,8,10,12}}[K]
    for m, c in C.items():
        print("size", m, "terms", len(c))
        p = guess(c)
        check(c, p)
        T[m] = {d: list(map(str, row)) for d, row in p.items()}
    Path(filename).write_text(json.dumps(T, sort_keys=True, indent=2) + chr(10))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    import sys

    V = {
        tuple(map(tuple, X)): (m, s, {int(j): v for j, v in w.items()})
        for X, m, s, w in json.loads(Path(sys.argv[1]).read_text())
    }
    print("orbit count", len(V))
    certify(V, sys.argv[2])
