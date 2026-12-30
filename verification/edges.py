"""Evaluate the pair catalogue and collect complete fibres."""

import sys
import json
from itertools import accumulate, product
from pathlib import Path
from collections import Counter, defaultdict
from functools import lru_cache

from cones import K, triang, index, dot

if not __debug__:
    raise RuntimeError("Enable assertions")


def pieces():
    for A, B in json.loads(Path(__file__).with_name(f"pairs{K}.json").read_text()):
        A, B = tuple(map(tuple, A)), tuple(map(tuple, B))
        images = dict(zip(A, B))
        for S in triang(A):
            q = index(S)
            assert q > 0
            rows = tuple(x + images[x] for x in S)
            columns = tuple(zip(*rows))
            steps = tuple(sum(x) for x in S)
            roots = 0
            for b in product(range(1, q + 1), repeat=len(S)):
                raw = tuple(dot(b, c) for c in columns)
                if any(t % q for t in raw[:K]):
                    continue
                assert all(t % q == 0 for t in raw[K:])
                root = tuple(t // q for t in raw)
                assert min(root) > 0 and sum(root[:K]) == sum(root[K:])
                roots += 1
                yield root, rows, steps
            assert roots == q


def visits(root, rows, steps, low, high):
    def go(z, n, j):
        if j == 0:
            s = steps[0]
            a = max(0, (low - n + s - 1) // s)
            for t in range(a, (high - n) // s + 1):
                yield n + t * s, tuple(x + t * y for x, y in zip(z, rows[0]))
            return
        while n <= high:
            yield from go(z, n, j - 1)
            n += steps[j]
            if n <= high:
                z = tuple(x + y for x, y in zip(z, rows[j]))

    yield from go(root, sum(root[:K]), len(rows) - 1)


@lru_cache(maxsize=250000)
def bracelet(g):
    return min(u[i:] + u[:i] for u in (g, g[::-1]) for i in range(K))


def edges(low, high):
    found = defaultdict(set)
    for root, rows, steps in pieces():
        for n, z in visits(root, rows, steps, low, high):
            a, b = bracelet(z[:K]), bracelet(z[K:])
            if a != b:
                found[n].add((a, b) if a < b else (b, a))
    return found


def points(word):
    return tuple(accumulate((0,) + word[:-1]))


def distances(word):
    A = points(word)
    n = sum(word)
    return tuple(
        sorted(min(y - x, n - y + x) for i, x in enumerate(A) for y in A[i + 1 :])
    )


def fibres(pairs):
    groups = defaultdict(set)
    signatures = {}
    for a, b in pairs:
        for x in (a, b):
            if x not in signatures:
                signatures[x] = distances(x)
        assert signatures[a] == signatures[b]
        groups[signatures[a]].update((a, b))
    assert sum(len(s) * (len(s) - 1) // 2 for s in groups.values()) == len(pairs)
    return groups



def check():
    data = edges(K, 48)
    seen = 0
    total_pairs = 0
    for line in Path("direct.txt").read_text().splitlines():
        k, n, count, *rest = line.split()
        n = int(n)
        if int(k) != K or n > 48:
            continue
        assert n == K + seen
        expected = {int(m): int(t) for m, t in (p.split("=") for p in rest)}
        assert sum(m * v for m, v in expected.items()) == int(count)
        expected.pop(1, None)
        out = fibres(data[n])
        result = Counter(map(len, out.values()))
        assert result == expected, (n, result, expected)
        total_pairs += len(data[n])
        seen += 1
    assert seen == 49-K
    print(K, "all orders through 48 agree, total distinct unordered pairs", total_pairs)


if __name__ == "__main__":
    check()
