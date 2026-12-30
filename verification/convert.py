"""Convert primitive row bases to paired nonnegative ray matrices."""

import json
from pathlib import Path
from collections import Counter
import sys
import time

k = int(sys.argv[1])
from cones import *
assert k == K and __debug__


def directed(rowset):
    return sorted(
        tuple(map(sum, (tuple(r[(a + j) % k] for j in range(p)) for r in rowset)))
        for a in range(k)
        for p in range(1, k)
    )


L = []
dims = Counter()
rays = Counter()
t0 = time.time()
for line in Path("basis" + str(k)).read_text().splitlines():
    z = list(map(int, line.split()))
    assert z and len(z) % (2 * k) == 0
    A = tuple(tuple(z[i : i + k]) for i in range(0, len(z), 2 * k))
    B = tuple(tuple(z[i + k : i + 2 * k]) for i in range(0, len(z), 2 * k))
    X = restrict(EYE, ker(A))
    assert X and dim(X) == len(A)
    Y = evalh(X, lift(A, B))
    assert evalh(Y, lift(B, A)) == X and covers(Y)
    assert directed(X) == directed(Y)
    assert tuple(map(sum, X)) == tuple(map(sum, Y))
    assert canon(X) != canon(Y)
    dims[dim(X)] += 1
    rays[len(X)] += 1
    L.append(canonpair(X, Y))
assert len(L) == len(set(L))
print(k, len(L), dims, rays, round(time.time() - t0, 2), "seconds")
Path("pairs" + str(k) + ".json").write_text(
    json.dumps(sorted(L), separators=(",", ":")) + chr(10)
)
