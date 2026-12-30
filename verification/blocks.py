"""Small factorizations and primitive exceptions for the structural theorem."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import gcd
from pathlib import Path
import json
from homometry import canonical, recover, signature, table
from fractions import Fraction as Q

# (weight, multiplicity) -> L, number of seeds, {primitive order: number of exceptions}
FAMILIES = {
    (6,4):(8,3,{24:2,32:4}),
    (6,5):(1,0,{31:1}),
    (7,5):(10,3,{}),
    (7,6):(12,2,{24:1}),
    (7,8):(12,1,{}),
    (8,5):(15,8,{28:6,30:4,32:8}),
    (8,8):(16,12,{}),
    (8,10):(15,4,{}),
    (8,12):(12,1,{}),
}


@cache
def shifts(A,n):
    return {tuple(sorted((b+s*x)%n for x in A)) for b in range(n) for s in (-1,1)}


@cache
def sets(n,k):
    return sorted({canonical((0,)+tail,n) for tail in combinations(range(1,n),k-1)})


def directed(A,n):
    return Counter((x-y)%n for x in A for y in A if x!=y)


@cache
def seeds(k):
    out=[]
    for q in range((k+1)//2,k-1):
        h=k-q
        L=q*h
        if not any(w==k and l==L and c for (w,_),(l,c,_) in FAMILIES.items()):
            continue
        assert not any(i*j+j*s+i*s==L for i in range(1,k) for j in range(1,k-i)
                       for s in [k-i-j] if s>0)
        seen=set()
        for P in sets(L,q):
            for R in sets(L,h):
                if q==h and R<P:
                    continue
                if len({(x-y)%L for x in P for y in R})!=L:
                    continue
                assert P!=R
                m,rem=divmod(len(shifts(P,L))*len(shifts(R,L)),L)
                assert rem==0
                key=tuple(sorted((directed(P,L)+directed(R,L)).items()))
                assert key not in seen
                seen.add(key)
                if (k,m) in FAMILIES and FAMILIES[k,m][0]==L:
                    out.append((m,L,P,R))
    assert Counter(m for m,L,P,R in out)==Counter({m:c for (w,m),(l,c,_) in FAMILIES.items() if w==k})
    return sorted(out)


def build(P,R,t,a):
    L=len(P)*len(R)
    assert 0<2*a<t
    return sorted({canonical([t*x for x in X]+[a+t*y for y in Y],L*t)
                   for X in shifts(P,L) for Y in shifts(R,L)})


def regular(k,n):
    out={}
    for m,L,P,R in seeds(k):
        if n%L:
            continue
        t=n//L
        for a in range(1,(t+1)//2):
            A=tuple(t*x for x in P)+tuple(a+t*x for x in R)
            D=signature(A,n)
            assert D not in out
            out[D]=m
    return out


def exceptional_rows(k):
    """Produce the exception list. Its verification uses recover, independently of edges."""
    from edges import K, edges, fibres, points
    assert k==K
    rows=[]
    for n in sorted({n for (w,m),(_,_,E) in FAMILIES.items() if w==k for n in E}):
        reg=regular(k,n)
        for D,G in sorted(fibres(edges(n,n)[n]).items()):
            m=len(G)
            if (k,m) not in FAMILIES or D in reg:
                continue
            A=min(canonical(points(g),n) for g in G)
            assert gcd(n,*A)==1
            rows.append([m,n,A])
    return sorted(rows)


def verify_blocks(k):
    rows=json.loads(Path(f'exceptions{k}.json').read_text())
    seen=set()
    for m,n,A in rows:
        assert len(A)==k and len(set(A))==k and A==sorted(A) and A[0]==0 and max(A)<n
        assert gcd(n,*A)==1
        D=signature(A,n)
        assert (n,D) not in seen and D not in regular(k,n)
        seen.add((n,D))
        assert len(recover(n,A))==m
    for (w,m),(L,c,E) in FAMILIES.items():
        if w!=k:
            continue
        assert Counter(n for mm,n,A in rows if mm==m)==Counter(E)
        expected={}
        if c:
            expected={L:(Q(-c,2),Q(c,2*L)),2*L:(Q(-c,2),)}
        for e,v in E.items():
            prev=expected.get(e,(Q(0),))
            expected[e]=(prev[0]+v,*prev[1:])
        expected={d:v for d,v in expected.items() if any(v)}
        assert table(k)[m]==expected,(k,m,table(k)[m],expected)
    for m,L,P,R in seeds(k):
        A=build(P,R,3,1)
        assert len(A)==m and A==recover(3*L,A[0])
    print('weight',k,'factorizations',len(seeds(k)),'primitive exceptions',len(rows))


if __name__=='__main__':
    import sys
    if len(sys.argv)>1:
        k=int(sys.argv[1])
        Path(f'build/exceptions{k}.json').write_text(json.dumps(exceptional_rows(k),indent=1)+'\n')
    else:
        for k in (6,7,8):
            verify_blocks(k)
