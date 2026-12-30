"""Expand the fifteen raw reference tables, without altering the input files."""
import gzip
from pathlib import Path

target=Path("build/reference")
target.mkdir(parents=True,exist_ok=True)
for k in (6,7,8):
    for c in [*range(2,k-1),k]:
        name=f"raw{k}-{c}"
        f=Path("reference")/name
        data=f.read_bytes() if f.exists() else gzip.decompress(f.with_suffix(".gz").read_bytes())
        (target/name).write_bytes(data)
