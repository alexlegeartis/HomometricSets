"""Check the compression of the supplied lists of linear graphs. Python 3.10+."""

import json
from itertools import accumulate
from collections import Counter
from math import gcd
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")


def read(name, k):
    return json.loads(Path(__file__).with_name(f"{name}{k}.json").read_text())


def formal_differences(A, d):
    return Counter(
        tuple(x - y for x, y in zip(a[:-1], b[:-1])) + ((a[-1] - b[-1]) % d,)
        for a in A
        for b in A
        if a != b
    )


def check_form(F, k):
    r, d, A, B = (F[key] for key in ("r", "d", "A", "B"))
    assert 0 <= r <= 4 and d >= 1
    for side in A, B:
        assert len(side) == len(set(map(tuple, side))) == k and [0] * (r + 1) in side
        assert all(len(v) == r + 1 and 0 <= v[-1] < d for v in side)
    D = formal_differences(A, d)
    assert D == formal_differences(B, d)
    # Each free variable is itself a difference. All variables therefore
    # specialize to integers at every integral word used in the certificates.
    for j in range(r):
        assert tuple(int(i == j) for i in range(r + 1)) in D
    # Differences of the torsion coefficients generate the entire finite factor.
    assert gcd(d, *(v[-1] for v in A)) == 1


def prefixes(X):
    return list(zip(*(tuple(accumulate([0] + row[:-1])) for row in X)))


def equivalent(A, B, T):
    """Equality up to translation and sign in Z^b / Z*T. Both sets contain 0."""

    def reduced(z):
        m = z[0] // T[0]
        return tuple(v - m * t for v, t in zip(z, T))

    expected = sorted(map(reduced, B))
    for root in A:
        for sign in 1, -1:
            if (
                sorted(
                    reduced(tuple(sign * (x - y) for x, y in zip(a, root))) for a in A
                )
                == expected
            ):
                return True
    return False


def check_graph(X, Y, F, u, arcs, k):
    r, d = F["r"], F["d"]
    assert X and len(X) == len(Y) and len(arcs) == r and gcd(d, u) == 1
    assert all(len(row) == k and min(row) >= 0 for row in X + Y)
    T = tuple(map(sum, X))
    assert min(T) > 0 and T == tuple(map(sum, Y))
    P, Q = prefixes(X), prefixes(Y)
    assert all(0 <= i < k and 0 <= j < k and i != j for i, j in arcs)
    # Work in units of 1/d to avoid division. The images of e_j are directed
    # differences of prefixes. The image of the torsion variable is u*T/d.
    cols = [tuple(d * (x - y) for x, y in zip(P[i], P[j])) for i, j in arcs]
    cols.append(tuple(u * t for t in T))

    def realize(A):
        return [
            tuple(sum(a * b for a, b in zip(row, v)) for v in zip(*cols)) for row in A
        ]

    A, B = realize(F["A"]), realize(F["B"])
    P, Q = [[tuple(d * x for x in v) for v in Z] for Z in (P, Q)]
    period = tuple(d * t for t in T)

    def matches(U, V):
        return equivalent(A, U, period) and equivalent(B, V, period)

    assert matches(P, Q) or matches(Q, P)


def verify(k):
    graphs, templates, certs = (read(name, k) for name in ("pairs", "templates", "map"))
    assert (len(graphs), len(templates)) == {6: (208, 37), 7: (2209, 265), 8: (19443, 1637)}[k]
    for j, F in enumerate(templates, 1):
        assert F["id"] == j
        check_form(F, k)
    assert {j for j, _, _ in certs} == set(range(1, len(templates) + 1))
    for (X, Y), (j, u, arcs) in zip(graphs, certs, strict=True):
        check_graph(X, Y, templates[j - 1], u, arcs, k)
    print(
        "k",
        k,
        "pairs",
        len(graphs),
        "templates",
        len(templates),
        "counts by free rank",
        dict(sorted(Counter(F["r"] for F in templates).items())),
    )


if __name__ == "__main__":
    for k in (6, 7, 8):
        verify(k)
