"""Recompute the LaTeX table bodies and compare with the article and supplement."""
from hashlib import sha256
from pathlib import Path
import runpy
import tempfile
import os

here = Path(__file__).resolve().parent
os.chdir(here)
source = here.parent/'paper'/'src'/'tables'
expected = {name: digest for digest, name in
            (line.split() for line in (here/'table-sha256.txt').read_text().splitlines())}

with tempfile.TemporaryDirectory() as output:
    os.environ['HOMOMETRY_OUTPUT'] = output
    runpy.run_path(str(here/'tables.py'), run_name='__main__')
    generated = {p.name: sha256(p.read_bytes()).hexdigest() for p in Path(output).glob('*.tex')}
    if generated != expected:
        raise SystemExit('Table data disagree with the reference digests')
    if source.is_dir():
        on_disk = {p.name: sha256(p.read_bytes()).hexdigest() for p in source.glob('*.tex')}
        if generated != on_disk:
            raise SystemExit('The typeset table inputs differ from the computation')
    print(f'PASS  {len(generated)} generated table files, including all three catalogues')
