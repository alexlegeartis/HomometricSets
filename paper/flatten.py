"""Generate self-contained LaTeX sources from the modular paper and tables."""
import re
from pathlib import Path

here = Path(__file__).resolve().parent
src = here/'src'
pattern = re.compile(r'\\input\{([a-z0-9/-]+)\}|\\readrows tables/([a-z0-9-]+)\.tex')

def expand(name):
    def replacement(match):
        if match[1]:
            return expand(match[1]).rstrip()
        # A tabular body is inlined without introducing a paragraph break.
        return (src/'tables'/(match[2]+'.tex')).read_text().rstrip()
    return pattern.sub(replacement,(src/(name+'.tex')).read_text())

for name, export in [('article','HomometricSets'),('catalogue','Catalogue')]:
    content = expand(name)
    content = content.replace(r'\makeatletter\let\readrows\@@input\makeatother'+'\n','')
    assert r'\readrows' not in content and r'\input{' not in content
    (here/(export+'.tex')).write_text(content)
