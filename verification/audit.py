"""Cross-check all table claims with exact integers and exhaustive small instances."""
from homometry import *
from blocks import verify_blocks, build, shifts
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Enable assertions")


def first_counts(k):
    return [(m,n,counts(k,n)[m]) for m in table(k)
            for n in [next(n for n in range(1,49) if counts(k,n)[m])]]


def check_counts():
    achieved=[]
    for k,b,pair,least in [(6,31,(Q(11,12),-1,Q(1,12)),248),
                           (7,47,(Q(3,4),-1,Q(1,4)),60),
                           (8,67,(Q(17,2),Q(-19,2),1),240)]:
        T=table(k)
        assert T[2][1]==pair and all(1 not in R for m,R in T.items() if m>2)
        assert all(d<=b or any(d%j==0 for j in range(2,d))
                   for d in [d for R in T.values() for d in R]+[F['d'] for F in records(k)])
        assert next(i for i in range(1,249) if all(counts(k,i).values()))==least
        assert all(counts(k,7440).values())
        achieved.extend((k,*x) for x in first_counts(k))
    print("first occurrences",achieved)
    sums=Counter()
    orders={k:[] for k in (*WEIGHTS,9)}
    for line in Path('direct.txt').read_text().splitlines():
        k,n,N,*rows=line.split()
        k,n,N=int(k),int(n),int(N)
        H={int(m):int(c) for m,c in (pair.split('=') for pair in rows)}
        assert sum(m*f for m,f in H.items())==N==bracelets(k,n)
        if k!=9:
            assert Counter(H)==Counter(counts(k,n,True)),(k,n)
        else:
            assert max(H)<=14 and (n!=42 or H.get(14)==1)
        sums[k]+=N
        orders[k].append(n)
    for k in WEIGHTS:
        assert orders[k]==list(range(k,65))+[71]
    assert orders[9]==list(range(9,43))
    total6=0
    for i,line in enumerate(Path('direct6.txt').read_text().splitlines(),6):
        n,N,*C=map(int,line.split())
        assert i==n and N==bracelets(6,n) and list(counts(6,n,True).values())==C
        total6+=N
    assert n==100
    sums[6]=total6
    assert sums=={6:99579524,7:53777249,8:351806556,9:24792158}
    print('Direct totals',sums,'for k=6,7,8',sum(sums[k] for k in WEIGHTS))


def scale_rows(k):
    return [(F['id'],*[[ -x for x,c in F[side]] for side in ('A','B')])
            for F in records(k) if F['d']==1 and F['r']==1]


def line_pairs():
    yield 6,2,(3,-1),(2,-1),[
        [(0,0),(1,0),(-2,1),(-2,2),(0,2),(-1,3)],
        [(0,0),(1,0),(2,1),(-1,2),(1,2),(-1,3)]]
    for k,j,A,B,h,l in [
        (7,5,[0,1,3,6],[0,3,5,6],5,1),
        (8,16,[0,1,7,9,13],[0,4,6,12,13],5,1),
        (8,17,[0,1,3,4,7],[0,3,4,6,7],5,1),
        (8,18,[0,2,3,6,9],[0,3,6,7,9],7,2)]:
        yield k,j,(-h,-1),((-4,-1) if h==5 else (-1,0)),[
            [(z,0) for z in G]+[(z,1) for z in (0,b,h)] for G,b in [(A,l),(B,h-l)]]
    C=[(-2,-1),(-2,0),(-2,1),(0,0),(1,0)]
    yield 8,19,(-3,-1),(-2,-1),[C+[(-1,-3),(0,-2),(0,1)],C+[(-1,3),(0,-1),(0,2)]]


def check_line():
    def canon(A):
        return min(sorted((s*(a-x),s*(b-y)) for a,b in A) for x,y in A for s in (1,-1))
    seen=[]
    for k,j,U,V,target in line_pairs():
        seen.append((k,j))
        F=records(k)[j-1]
        assert F['id']==j and F['d']==1 and F['r']==2
        assert abs(U[0]*V[1]-U[1]*V[0])==1
        data=[[(a*U[0]+b*V[0],a*U[1]+b*V[1]) for a,b,c in F[s]] for s in 'AB']
        assert sorted(map(canon,data))==sorted(map(canon,target))
    for k,ct in zip(WEIGHTS,[1,6,17]):
        I=[(k,F['id']) for F in records(k) if F['d']==1]
        assert len(I)==ct and I==[p for p in seen if p[0]==k]+[(k,j) for j,A,B in scale_rows(k)]
        for j,A,B in scale_rows(k):
            assert A==sorted(A) and B==sorted(B) and min(A)==min(B)==0
    print('Real-line tables verified')


def check_examples():
    for k in WEIGHTS:
        for f,line in zip(records(k),Path(f'witnesses{k}.txt').read_text().splitlines(),strict=True):
            j,n,*v=map(int,line.split())
            assert f['id']==j
            evaluate(f,n,v)
    A=(0,1,3,8,12,18)
    assert signature(A,31)==tuple(range(1,16))
    assert recover(31,A)==sorted(canonical(tuple(x*2**i for x in A),31) for i in range(5))
    P=(0,1,2,3,5,6,11)
    assert len(shifts(P,14))==28 and len(build(P,(0,7),3,1))==14
    assert len(recover(42,build(P,(0,7),3,1)[0]))==14
    for k in WEIGHTS:
        assert sum(counts(k,24).values())=={6:275,7:676,8:2532}[k]
        verify_blocks(k)


if __name__=="__main__":
    check_counts()
    check_line()
    check_examples()
