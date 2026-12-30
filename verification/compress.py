"""Group equivalent presentations. Verification uses only the saved substitutions."""

from cones import *
from collections import Counter, defaultdict
from time import time
import json
from functools import lru_cache


def cyclic(A, B, d, u):
    def rep(A):
        xs = sorted(u * x[0] % d for x in A)
        g = tuple(b - a for a, b in zip(xs, xs[1:] + [xs[0] + d]))
        return min(h[i:] + h[:i] for h in (g, g[::-1]) for i in range(len(h)))

    return tuple(sorted((rep(A), rep(B))))


def fingerprint(C):
    v = defaultdict(list)
    for p, m in C.items():
        v[p[:-1]].append(m)
    return {x: (gcd(*x), tuple(sorted(W))) for x, W in v.items()}


def differences(A, d):
    return Counter(
        tuple(x - y for x, y in zip(p[:-1], q[:-1])) + ((p[-1] - q[-1]) % d,)
        for p in A
        for q in A
        if p != q
    )


def actfree(x, S, u, d):
    if not S:
        return (0,) * (len(x) - 1) + (x[-1] * u % d,)
    return tuple(sum(a * b for a, b in zip(x, z)) for z in zip(*S, strict=True))[
        :-1
    ] + ((x[-1] * u + sum(a * b[-1] for a, b in zip(x, S))) % d,)


def keyrep(A, d):
    fields = []
    for s in (1, -1):
        mn = min(tuple(s * a for a in v[:-1]) for v in A)
        for o in A:
            if tuple(s * a for a in o[:-1]) != mn:
                continue
            fields.append(
                tuple(
                    sorted(
                        tuple(s * (x - y) for x, y in zip(v[:-1], o[:-1]))
                        + ((s * (v[-1] - o[-1])) % d,)
                        for v in A
                    )
                )
            )
    return min(fields)


def keypair(A, B, d):
    return tuple(sorted((keyrep(A, d), keyrep(B, d))))


@lru_cache(maxsize=6000)
def mat(A, B, d, r):
    if r == 0:
        return min(cyclic(A, B, d, u) for u in range(1, d + 1) if gcd(u, d) == 1)
    C = differences(A, d)
    assert C == differences(B, d)
    Z = [tuple(int(i == j) for i in range(r)) + (0,) for j in range(r)]
    assert all(C[z] for z in Z)
    return C, Z


def candidate(A, B, d, r, C, Z, ref):
    R, AB = ref
    if sorted(C.values()) != sorted(R.values()):
        return False
    F = fingerprint(C)
    H = fingerprint(R)
    if sorted(F.values()) != sorted(H.values()):
        return False
    opt = [
        tuple(
            p
            for p, m in R.items()
            if F[z[:-1]] == H[p[:-1]] and m == C[z] and any(p[:-1])
        )
        for z in Z
    ]
    test = [[] for _ in range(r + 1)]
    for p, m in C.items():
        if p in Z or tuple(-a for a in p) in Z or p[:-1] < (0,) * r:
            continue
        j = max([0] + [i + 1 for i, a in enumerate(p[:-1]) if a])
        test[j].append((p, m))

    def go(S, u):
        j = len(S)
        if j == r and abs(det([p[:-1] for p in S])) != 1:
            return False
        for x, m in test[j]:
            if R.get(actfree(x, S, u, d)) != m:
                return False
        if j == r:
            return (
                (S, u)
                if keypair(
                    [actfree(x, S, u, d) for x in A],
                    [actfree(x, S, u, d) for x in B],
                    d,
                )
                == AB
                else None
            )
        for v in opt[j]:
            if all(
                v[:-1] != w[:-1] and any(a + b for a, b in zip(v[:-1], w[:-1]))
                for w in S
            ):
                z = go(S + (v,), u)
                if z:
                    return z

    for u in range(1, d + 1):
        if gcd(u, d) == 1:
            z = go((), u)
            if z:
                return z


def classify(P, k):
    sheets = []
    certs = []
    refs = defaultdict(list)
    seen = {}
    t0 = time()
    for i, (r, d, A, B) in enumerate(P):
        if i % 500 == 0:
            print("progress", i, len(sheets), round(time() - t0, 1), flush=True)
        A, B = tuple(map(tuple, A)), tuple(map(tuple, B))
        assert len(set(A)) == len(A) == len(set(B)) == len(B)
        assert differences(A, d) == differences(B, d)
        assert keyrep(A, d) != keyrep(B, d) and (0,) * (r + 1) in A
        assert gcd(d, *(v[-1] for v in A)) == 1
        L = mat(A, B, d, r)
        if r == 0:
            if (d, L) not in seen:
                seen[d, L] = len(sheets)
                sheets.append((r, d, A, B))
            h = seen[d, L]
            _, _, aa, bb = sheets[h]
            u = next(
                u
                for u in range(1, d + 1)
                if gcd(u, d) == 1 and cyclic(aa, bb, d, u) == cyclic(A, B, d, 1)
            )
            S = ()
        else:
            C, Z = L
            for h in refs[r, d]:
                _, _, aa, bb = sheets[h]
                matc = candidate(
                    aa, bb, d, r, *mat(aa, bb, d, r), (C, keypair(A, B, d))
                )
                if matc:
                    S, u = matc
                    break
            else:
                h = len(sheets)
                refs[r, d].append(h)
                sheets.append((r, d, A, B))
                S = Z
                u = 1
        U = [
            next(
                (i, j)
                for i in range(k)
                for j in range(k)
                if tuple(x - y for x, y in zip(A[i][:-1], A[j][:-1]))
                + ((A[i][-1] - A[j][-1]) % d,)
                == v
            )
            for v in S
        ]
        certs.append((h, u, U))
    order = sorted(range(len(sheets)), key=lambda i: (-sheets[i][0], *sheets[i][1:]))
    info = [
        dict(id=j + 1, r=sheets[h][0], d=sheets[h][1], A=sheets[h][2], B=sheets[h][3])
        for j, h in enumerate(order)
    ]
    certs = [(order.index(h) + 1, u, U) for h, u, U in certs]
    print(k, len(certs), len(info), Counter(t["r"] for t in info), time() - t0)
    for n, data in [("templates", info), ("map", certs)]:
        with open("build/" + n + str(k) + ".json", "w") as f:
            print(
                "[\n"
                + ",\n".join(json.dumps(x, separators=(",", ":")) for x in data)
                + "\n]",
                file=f,
            )


classify(json.load(open(f"build/rawcoords{K}.json")), K)
