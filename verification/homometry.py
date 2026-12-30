"""Counts by fibre size, individual reconstructions and catalogue evaluations."""
import argparse
import os
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb, gcd
from pathlib import Path
import json

root = Path(__file__).resolve().parent
WEIGHTS = (6, 7, 8)


@cache
def table(k):
    if k not in WEIGHTS:
        raise ValueError("Weight must be 6, 7 or 8")
    T = json.loads((root / f"counts{k}.json").read_text())
    return {int(m): {int(d): tuple(map(Fraction,C)) for d,C in P.items()}
            for m,P in T.items()}


def bracelets(k,n):
    """Dihedral orbit count, including sets with nontrivial stabilizer."""
    rotations = sum(sum(gcd(j,d)==1 for j in range(1,d+1))*comb(n//d,k//d)
                    for d in range(1,k+1) if n%d==0 and k%d==0)
    def fixed(f):
        return sum(comb(f,b)*comb((n-f)//2,(k-b)//2)
                   for b in range(f+1) if b<=k and (k-b)%2==0)
    reflections = n*fixed(1) if n%2 else (n//2)*(fixed(0)+fixed(2))
    ans,r = divmod(rotations+reflections,2*n)
    assert r==0
    return ans


def counts(k,n,singletons=False):
    if n < 1:
        raise ValueError("The order must be positive")
    H = {}
    for m,rows in sorted(table(k).items()):
        v = sum((a*n**j for d,C in rows.items() if n%d==0 for j,a in enumerate(C)),Fraction())
        assert v>=0 and v.denominator==1
        H[m]=int(v)
    if singletons:
        a = bracelets(k,n)-sum(m*v for m,v in H.items())
        assert a>=0
        return {1:a,**H}
    return H


@cache
def records(k):
    return json.loads((root/f"templates{k}.json").read_text())


def canonical(P,n):
    return min(tuple(sorted((s*(v-o))%n for v in P)) for o in P for s in (1,-1))


def signature(P,n):
    return tuple(sorted(min(abs(x-y),n-abs(x-y)) for x,y in combinations(P,2)))


def evaluate(F,n,args):
    k,r,d = len(F["A"]), F["r"], F["d"]
    if n<k or len(args)!=r+1 or n//gcd(n,args[-1])!=d:
        raise ValueError(f"Require n >= {k} and {r} parameters followed by t of order {d}")
    def realize(row):
        return sum(a*b for a,b in zip(row,args,strict=True))%n
    A,B = (sorted(map(realize,F[s])) for s in ("A","B"))
    if any(len(set(S))<k for S in (A,B)):
        raise ValueError("A repeated point occurs")
    if canonical(A,n)==canonical(B,n):
        raise ValueError("The two sets are congruent")
    assert signature(A,n)==signature(B,n)
    return A,B,signature(A,n)


def recover(n,pitches):
    """Anchor a shortest interval and exhaust the remaining distance budget."""
    if n<1:
        raise ValueError("Positive order required")
    pitches=tuple(x%n for x in pitches)
    k=len(pitches)
    if k<2 or len(set(pitches))!=k:
        raise ValueError("Expected distinct pitches")
    sig=signature(pitches,n)
    s=sig[0]
    left=Counter(sig)
    left[s]-=1
    options=sorted({x for d in sig for x in (d,n-d) if x>s})
    solutions=set()
    def visit(P,lo):
        if len(P)==k:
            assert not any(left.values())
            solutions.add(canonical(P,n))
            return
        for i in range(lo,len(options)):
            x=options[i]
            used=Counter(min(x-y,n-x+y) for y in P)
            if all(left[d]>=c for d,c in used.items()):
                left.subtract(used)
                visit(P+(x,),i+1)
                left.update(used)
    visit((0,s),0)
    return sorted(solutions)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    cmd=parser.add_subparsers(dest='task',required=True)
    p=cmd.add_parser('counts',help='count classes at one or more orders')
    p.add_argument('k',type=int,choices=WEIGHTS)
    p.add_argument('orders',type=int,nargs='+')
    p.add_argument('--all',action='store_true',help='include singleton classes')
    p=cmd.add_parser('fibre',help='find the whole fibre of a chord')
    p.add_argument('n',type=int)
    p.add_argument('pitches',type=int,nargs='+')
    p=cmd.add_parser('list',help='enumerate at a modest order, optionally printing classes of size m')
    p.add_argument('k',type=int,choices=WEIGHTS)
    p.add_argument('n',type=int)
    p.add_argument('m',type=int,nargs='?')
    p=cmd.add_parser('record',help='print a witness or supply n, free variables and t')
    p.add_argument('k',type=int,choices=WEIGHTS)
    p.add_argument('id',type=int)
    p.add_argument('values',type=int,nargs='*')
    a=parser.parse_args()
    if a.task=='counts':
        for n in a.orders:
            print(a.k,n,counts(a.k,n,a.all))
    elif a.task=='fibre':
        out=recover(a.n,a.pitches)
        print('Multiplicity',len(out),'distances',*signature(out[0],a.n))
        for A in out:
            print(*A)
    elif a.task=='list':
        if a.n<a.k or (a.m is not None and a.m<2):
            parser.error('Require n >= k and, if specified, m >= 2')
        os.environ['WEIGHT']=str(a.k)
        from edges import edges, fibres, points
        groups=fibres(edges(a.n,a.n)[a.n])
        result=Counter(map(len,groups.values()))
        assert result==Counter(counts(a.k,a.n))
        print(a.k,a.n,dict(sorted(result.items())))
        if a.m:
            for D,G in sorted(groups.items()):
                if len(G)==a.m:
                    print('Distances',*D)
                    for g in sorted(G):
                        print(*points(g))
    else:
        forms=records(a.k)
        if not 1<=a.id<=len(forms):
            parser.error('Record number out of range')
        if a.values:
            n,*v=a.values
        else:
            line=(root/f'witnesses{a.k}.txt').read_text().splitlines()[a.id-1]
            j,n,*v=map(int,line.split())
            assert j==a.id
        A,B,D=evaluate(forms[a.id-1],n,v)
        print('Weight',a.k,'record',a.id,'order',n,'free parameters',v[:-1],'t',v[-1])
        print('A',*A)
        print('B',*B)
        print('Distances',*D)


if __name__=='__main__':
    try:
        main()
    except ValueError as exc:
        raise SystemExit(str(exc))
