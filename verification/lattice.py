"""Positive source spaces, multiplicities and inversion weights in weights six to eight."""

from cones import *
from collections import Counter, defaultdict
from time import time
import sys


@cache
def minn(x):
    W = [act(x, p) for p in D]
    mi = min(W)
    return mi, tuple(p for p, v in zip(D, W) if v == mi)


def normy(Y):
    return min(actm(Y, p) for p in minn(Y[0])[1])


from ctypes import c_int, c_int64, CDLL, POINTER
import array
from itertools import chain

lib = CDLL(f"./build/index{K}.so")
lib.reset_index.argtypes = (c_int,)
lib.register_space.argtypes = (c_int, c_int, c_int, POINTER(c_int64))
lib.reset_index.restype = lib.register_space.restype = None
f = lib.screen
f.restype = c_int
f.argtypes = (
    c_int,
    c_int,
    POINTER(c_int64),
    POINTER(c_int64),
    POINTER(c_int),
    c_int,
    c_int,
)


def checked(A):
    assert max(map(abs, A), default=0) < 2**14
    return (c_int64 * len(A)).from_buffer(A)


class Test:
    def __init__(self, states):
        self.st = list(states)
        tab = array.array("q")
        lib.reset_index(len(self.st))
        for j, u in enumerate(self.st):
            lib.register_space(
                j, len(u), dim(u), checked(array.array("q", chain.from_iterable(u)))
            )
            v = ker(u)
            tab.append(len(v))
            for w in v:
                tab.extend(w)
            tab.extend([0] * (K * (K - 1 - len(v))))
        self.mat = checked(tab)
        self.out = (c_int * len(self.st))()

    def apply(self, X, meet=False):
        a = checked(array.array("q", chain.from_iterable(X)))
        k = f(
            len(self.st),
            len(X),
            a,
            self.mat,
            self.out,
            int(meet),
            0 if "--plain" in sys.argv else dim(X),
        )
        return [self.st[i] for i in self.out[:k] if i >= 0], [
            self.st[~i] for i in self.out[:k] if i < 0
        ]


def im(X, over, G):
    a = set()
    for U in over:
        for Y in G.get(U, ()):
            a.add(normy(evalh(X, lift(U, Y))))
    return a


def cuts(X, H):
    L = [lift(X, Y) for Y in H]
    for A, B in [(EYE, EYE)] + list(combinations(L, 2)):
        for p in D:
            yield restrict(
                X,
                tuple(tuple(a - b for a, b in zip(u, v)) for u, v in zip(A, act(B, p))),
            )


def lattice(G, extra=True):
    bins = {i: set() for i in range(1, 6)}
    for U in G:
        assert 1 <= dim(U) <= 5
        bins[dim(U)].add(orbit(U)[0])
    t0 = time()
    vals = {}
    for i in range(5, 0, -1):
        here = sorted(bins[i])
        side = [
            U for k in range(max(2, i), 6) for W in sorted(bins[k]) for U in orbit(W)
        ]
        print("level", i, len(here), len(side), time() - t0, flush=True)
        owners = {U: W for k in range(max(2, i), 6) for W in bins[k] for U in orbit(W)}
        test = Test(side)
        candidates = 0
        for ix, X in enumerate(here):
            if ix % 2000 == 1999:
                print("step", i, ix, time() - t0, flush=True)
            over, possible = test.apply(X, i >= 2)
            if X in over:
                over.remove(X)
            for U in possible:
                candidates += 1
                Y = restrict(X, ker(U))
                if Y:
                    assert dim(Y) < i
                    bins[dim(Y)].add(orbit(Y)[0])
            H = im(X, over + [X], G)
            H.add(normy(X))
            if extra and i >= 2:
                for Y in cuts(X, H):
                    if Y and Y != X:
                        assert dim(Y) < i
                        bins[dim(Y)].add(orbit(Y)[0])
            s = sum(actm(X, p) == X for p in D)
            w = Counter()
            if len(H) > 1:
                w[len(H)] = s
            for U in over:
                w.subtract(vals[owners[U]][2])
            vals[X] = len(H), s, w
        print(
            "stats",
            i,
            len(here),
            candidates,
            Counter(vals[X][0] for X in here),
            time() - t0,
            flush=True,
        )
    return vals


import json
from pathlib import Path


def read_pairs():
    G = defaultdict(set)
    for X, Y in json.loads(Path(f"pairs{K}.json").read_text()):
        X, Y = tuple(map(tuple, X)), tuple(map(tuple, Y))
        for A, B in ((X, Y), (Y, X)):
            low = orbit(A)[0]
            for p in D:
                W = actm(A, p)
                order = tuple(sorted(range(len(W)), key=W.__getitem__))
                U = act(W, order)
                if len(U) == 1 and U != low:
                    continue
                G[U].add(normy(act(B, order)))
    print("G", len(G), sum(map(len, G.values())))
    return G


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    vals = lattice(read_pairs())
    print("orbits", len(vals))
    Path(sys.argv[1]).write_text(
        json.dumps(
            [[X, m, s, dict(w)] for X, (m, s, w) in sorted(vals.items())],
            separators=(",", ":"),
            sort_keys=True,
        )
        + chr(10)
    )
