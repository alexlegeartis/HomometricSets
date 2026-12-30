"""Common gap positions, modulo the two dihedral actions and exchange."""

from itertools import combinations, permutations
import sys
from math import factorial

if not __debug__:
    raise RuntimeError("Enable assertions")


def patterns(k, c):
    G = [tuple((i + s * j) % k for j in range(k)) for i in range(k) for s in [1, -1]]
    out = []
    for I in combinations(range(k), c):
        a = tuple(1 + I.index(i) if i in I else 0 for i in range(k))
        act = [tuple(a[i] for i in p) for p in G]
        if tuple(bool(u) for u in a) != min(tuple(bool(v) for v in m) for m in act):
            continue
        H = [
            tuple(x - 1 for x in m if x)
            for m in act
            if tuple(map(bool, m)) == tuple(map(bool, a))
        ]
        out.append((a, H))

    def inv(q):
        return tuple(q.index(i) for i in range(c))

    for a, H in out:
        for b, J in out:
            if b < a:
                continue
            seen = set()
            for q in permutations(range(c)):
                if q in seen:
                    continue
                for z in ([q, inv(q)] if a == b else [q]):
                    for s in H:
                        u = inv(s)
                        for t in J:
                            seen.add(tuple(u[z[j]] for j in t))
                yield a, tuple(1 + q[i - 1] if i else 0 for i in b)
            assert len(seen) == factorial(c)


if __name__ == "__main__":
    k = int(sys.argv[1])
    for c in range(2, k + 1):
        if c == k - 1:
            continue
        for a, b in patterns(k, c):
            print(c, "".join(map(str, a)), "".join(map(str, b)))
