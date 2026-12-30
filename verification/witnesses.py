"""Generate or check a private edge for every template."""

from verify import read, check_form
import random, subprocess, sys
from pathlib import Path

K = int(sys.argv[1])
assert K in [6, 7, 8] and __debug__
forms = read("templates", K)
rng = random.Random(30122026)
generate = "--generate" in sys.argv
lines = [str(len(forms))]
for f in forms:
    check_form(f, K)
    lines.append(
        " ".join(
            map(
                str, [f["id"], f["r"], f["d"]] + [a for v in f["A"] + f["B"] for a in v]
            )
        )
    )
lines.append(str(len(forms)))
if not generate:
    rows = Path(f"witnesses{K}.txt").read_text().splitlines()
    assert len(rows) == len(forms)
for i, f in enumerate(forms):
    r, d = f["r"], f["d"]
    if generate:
        tries = []
        for t in ([1] if r == 0 else [127, 251, 503, 1009, 1009, 1009, 1009, 1009]):
            n = t * d
            tries.append([n] + [rng.randrange(n) for _ in range(r)] + [t % n])
    else:
        j, *a = map(int, rows[i].split())
        assert j == i + 1 and len(a) == 2 + r
        tries = [a]
    lines.append(f"{i+1} {len(tries)}")
    lines.extend(" ".join(map(str, t)) for t in tries)
out = subprocess.run(
    [f"build/private{K}"],
    input="\n".join(lines) + "\n",
    text=True,
    stdout=subprocess.PIPE,
    check=True,
)
if generate:
    Path(f"build/witnesses{K}.txt").write_text(out.stdout)
else:
    assert out.stdout.splitlines() == rows
print("verified private pairs", len(forms))
