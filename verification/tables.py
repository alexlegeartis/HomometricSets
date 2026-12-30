"""Generate all numerical appendices and the extended catalogue from proof data."""
from pathlib import Path
from math import lcm,ceil
from itertools import zip_longest
from audit import scale_rows, first_counts
from blocks import seeds
from homometry import WEIGHTS,table,records
from collections import Counter
import json
import os


def lin(vals,symbols):
    s=''
    for v,x in zip(vals,symbols,strict=True):
        if not v:
            continue
        s+=('-' if v<0 else '+' if s else '')
        s+=('' if abs(v)==1 and x else str(abs(v)))+x
    return s or '0'


def poly(row):
    d=lcm(*(q.denominator for q in row))
    sym=['','n','n^2','n^3','n^4']
    top=lin([int(x*d) for x in row[::-1]],sym[:len(row)][::-1])
    if d==1:
        return top
    return ('('+top+')' if len(row)>1 else top)+'/'+str(d)


def write(name,rows):
    (Path(os.environ.get('HOMOMETRY_OUTPUT','.'))/(name+'.tex')).write_text('\n'.join(rows)+'\n')


def fmt(a):
    return '$'+','.join(map(str,a))+'$'


def row(*args):
    return ' & '.join(map(str,args))+r'\\'


def symbolic(f,side):
    r,d=f['r'],f['d']
    def coord(v):
        t=v[-1]
        if 2*t>d:
            t-=d
        return lin(v[:-1]+[t],'xyzw'[:r]+'t')
    return r',\,'.join(coord(z) for z in f[side])


def chunks(X,n):
    k=ceil(len(X)/n)
    for i in range(k):
        yield X[i*len(X)//k:(i+1)*len(X)//k]


def counts_table(k):
    R=table(k)
    if k==6:
        ds=sorted({d for P in R.values() for d in P})
        write('counts6',[row(d,*['$'+poly(P[d])+'$' if d in P else '' for _,P in sorted(R.items())]) for d in ds])
    else:
        def entries(only2):
            return [(m,d,'$'+poly(v)+'$') for m,P in sorted(R.items()) if (m==2)==only2 for d,v in sorted(P.items())]
        V=[(d,x) for m,d,x in entries(True)]
        X=entries(False)
        write(f'counts{k}a',[row(*a,*b) for a,b in zip(V[:len(V)//2],V[len(V)//2:],strict=True)])
        mid=(len(X)+1)//2 if k==7 else 30
        write(f'counts{k}b',[row(*a,*b) for a,b in zip_longest(X[:mid],X[mid:],fillvalue=('','',''))])


def catalogue(k):
    parts=[]
    for isfree,lim in [(True,16),(False,40)]:
        for part in chunks([f for f in records(k) if bool(f['r'])==isfree],lim):
            a,b=part[0]['id'],part[-1]['id']
            parts.append(r'\recordpage{'+str(k)+'}{'+str(a)+'}{'+str(b)+'}{'+('Free variables' if isfree else 'Subgroup pairs')+'}')
            if isfree:
                parts += [r'{\small The order of $t$ is $d$. Choose the first $r$ of $x,y,z,w$ freely in $\Z_n$.}',
                  r'\begin{center}\small\setlength{\tabcolsep}{3pt}\renewcommand{\arraystretch}{1.13}\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}rrrcl@{}}\toprule ID&$r$&$d$&&Points modulo $n$\\\midrule']
                for f in part:
                    parts += [r'\textbf{'+str(f['id'])+'} & '+str(f['r'])+' & '+str(f['d'])+r' & \textcolor{sea}{$A$} & $'+symbolic(f,'A')+r'$\\',
                    r'&&& \textcolor{carmine}{$B$} & $'+symbolic(f,'B')+r'$\\[4pt]']
            else:
                parts += [r'{\small Multiply each entry by $t$ of exact order $d$ in $\Z_n$. Each row describes a pair.}',
                  r'\begin{center}\small\setlength{\tabcolsep}{3pt}\renewcommand{\arraystretch}{1.29}\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}rrll@{}}\toprule ID&$d$&$A$&$B$\\\midrule']
                for f in part:
                    parts.append(row(r'\textbf{'+str(f['id'])+'}',f['d'],*[fmt(sorted(z[0] for z in f[s])) for s in 'AB']))
            parts.append(r'\bottomrule\end{tabular*}\end{center}')
    write(f'catalogue{k}',parts)


def gap_counts(k):
    V=json.loads(Path(f'reference/flats{k}.json').read_text())
    import os,sys
    os.environ['WEIGHT']=str(k)
    sys.modules.pop("cones",None)
    from cones import dim
    C=Counter((dim(tuple(map(tuple,X))),m) for X,m,s,w in V)
    return [row(k,d,*[C[d,m] or r'\dash' for m in [1,2,3,4,5,6,8,10,12]])
            for d in range(max(d for d,m in C),0,-1)]


if __name__=='__main__':
    for k in WEIGHTS:
        counts_table(k)
        catalogue(k)
    write('line-rows',[row(k,i,fmt(A),fmt(B)) for k in WEIGHTS for i,A,B in scale_rows(k)])
    write('block-rows',[row(k,m,L,fmt(P),fmt(R)) for k in WEIGHTS for m,L,P,R in seeds(k)])
    write('exception-rows',[row(k,m,n,fmt(A)) for k in WEIGHTS for m,n,A in json.loads(Path(f'exceptions{k}.json').read_text())])
    write('first-rows',[row(k,*[dict((m,n) for m,n,H in first_counts(k)).get(m,r'\dash') for m in [2,3,4,5,6,8,10,12]]) for k in WEIGHTS])
    write('gap-rows',[x for k in WEIGHTS for x in gap_counts(k)])
