"""Direct finite-field checks for the binary ring determinant and rank formulas.

Python 3.10+, standard library.  Run: python check.py
All ranks are computed on the original trace flattening by Gaussian elimination.
These finite checks are independent of the proof of the general statements.
"""
from itertools import permutations, product
from random import Random
from math import prod, comb
from fractions import Fraction

rng = Random(20261226)
perms = list(permutations(range(3)))


def mm(a,b):
    x,y,z,w = a
    r,s,t,u = b
    return x*r+y*t, x*s+y*u, z*r+w*t, z*s+w*u


def rankdet(rows,p):
    rows = [[x%p for x in row] for row in rows]
    h,n = len(rows),len(rows[0])
    r,det = 0,1
    for j in range(n):
        k = next((k for k in range(r,h) if rows[k][j]),None)
        if k is None:
            continue
        if k != r:
            rows[r],rows[k] = rows[k],rows[r]
            det = -det
        d = rows[r][j]
        det = det*d%p
        iv = pow(d,-1,p)
        for i in range(r+1,h):
            c = rows[i][j]*iv%p
            if c:
                rows[i][j:] = [(x-c*y)%p for x,y in zip(rows[i][j:],rows[r][j:])]
        r += 1
        if r == h:
            break
    return r,det%p if r==n==h else 0


def flatten(xs):
    block = [(1,0,0,1)]
    for pair in xs:
        block = [mm(x,y) for x in block for y in pair]
    n = 1<<(len(xs)//2)
    idx = [sum(((i>>j)&1)<<(2*j) for j in range(len(xs)//2)) for i in range(n)]
    return [[block[2*i+j][0]+block[2*i+j][3] for j in idx] for i in idx]


def dual(xs,p):
    n = len(xs)
    pairs = []
    for A,B in zip(xs,xs[1:]+xs[:1]):
        a = [mm(x,y) for x in A for y in B]
        c = [[(-1)**(i+j)*rankdet([w[:j]+w[j+1:] for k,w in enumerate(a) if i!=k],p)[1]
              for j in range(4)] for i in range(4)]
        reshaped = [[c[2*q+r][2*u+v] for r,v in product(range(2),repeat=2)]
                    for q,u in product(range(2),repeat=2)]
        assert rankdet(reshaped,p)[0]<=2
        pairs.append(c)
    words = list(product((0,1),repeat=n//2))
    def entry(x,y):
        seq = [b for t in zip(x,y) for b in t]
        def part(st):
            w = (1,0,0,1)
            for k in range(st,n,2):
                w = mm(w,pairs[k][2*seq[k]+seq[(k+1)%n]])
            return w[0]+w[-1]
        return (part(1)-part(0))%p
    return [[entry(x,y) for x in words] for y in words]


def verify(xs,p,inverse=False):
    bs = [rankdet([mm(a,b) for a in A for b in B],p)[1]
          for A,B in zip(xs,xs[1:]+xs[:1])]
    D = (prod(bs[1::2])-prod(bs[::2]))%p
    F = flatten(xs)
    rank,det = rankdet(F,p)
    n = 1<<(len(xs)//2)
    assert det == pow(D,n//4,p), (p,xs,bs,D,rank,det)
    assert (rank==n if D else rank<=3*n//4), (p,xs,rank)
    if inverse:
        G = dual(xs,p)
        for A,B in ((F,G),(G,F)):
            cols = list(zip(*B))
            for i,row in enumerate(A):
                for j,col in enumerate(cols):
                    assert sum(q*r for q,r in zip(row,col))%p==D*(i==j)
    return rank


def tensor(p):
    return tuple(tuple(rng.randrange(p) for _ in range(4)) for _ in range(2))


def orient(X,order):
    # order identifies the original slots used for left, physical, right.
    def at(a,b,c):
        x = [0]*3
        for k,v in zip(order,(a,b,c)):
            x[k] = v
        return X[x[0]][2*x[1]+x[2]]
    return tuple(tuple(at(a,b,c) for a,c in product(range(2),repeat=2))
                 for b in range(2))


def balanced(types):
    def pairs(k):
        return sorted(tuple(sorted((types[i][1],types[(i+1)%len(types)][0])))
                      for i in range(k,len(types),2))
    return pairs(0) == pairs(1)


def arbitrary():
    count = 0
    for p in (2,3,5,101,1000003):
        for d in range(2,7):
            for _ in range(12):
                verify([tensor(p) for _ in range(2*d)],p,inverse=d<=5)
                count += 1
    print("Independent tensors, five characteristics:",count)
    print("Cofactor reshaping and both product identities: 240")


def orientations():
    p = 1000003
    X = tensor(p)
    libs = [orient(X,o) for o in perms]
    for d in (2,3):
        hit = [0,0]
        # One slot ordering is fixed using a global permutation of all slots.
        for seq in product(range(6), repeat=2*d-1):
            seq = (0,)+seq
            b = balanced([(perms[i][0],perms[i][2]) for i in seq])
            rank = verify([libs[i] for i in seq],p)
            assert rank == (3*2**(d-2) if b else 2**d),(seq,b,rank)
            hit[b] += 1
        print("One tensor,",2*d,"sites up to a common renaming, full / balanced:",*hit)


def sharing():
    p = 1000003
    ts = [tensor(p) for _ in range(3)]
    for d in range(2,7):
        hit = [0,0]
        for test in range(48):
            seq = [(rng.randrange(3),rng.choice(perms)) for _ in range(2*d)]
            if test%2 == 0:
                # Odd periods, repeated an even number of times, give balanced samples.
                k = d
                while k%2==0:
                    k //= 2
                seq = seq[:k]*(2*d//k)
            b = balanced([((c,o[0]),(c,o[2])) for c,o in seq])
            rank = verify([orient(ts[c],o) for c,o in seq],p)
            assert rank == (3*2**(d-2) if b else 2**d),(seq,b,rank)
            hit[b] += 1
        print("Three available tensors,",2*d,"sites, full / balanced:",*hit)


def special():
    for d in range(2,8):
        for q in (-1,2):
            X = ((1,1,0,0),(0,0,1,q))
            rank = verify([X]*(2*d),1000003)
            assert rank == (2**(d-1) if q==-1 else 3*2**(d-2))
    print("Uniform exceptional and ordinary tensors, 4 through 14 sites: 12")


def attached():
    """Contract subdivided cycles directly, including all terminal and branch legs."""
    p = 1000003
    X = tensor(p)
    # At an added pair of terminals a,b, the branch spin t is contracted
    # between the physical slots of the new cycle vertex and its child.
    G = {(a,b):tuple(X[0][2*a+b]*q + X[1][2*a+b]*r for q,r in zip(*X))
         for a,b in product(range(2),repeat=2)}
    count = 0
    for d in (2,3):
        for flags in product((0,1), repeat=2*d):
            k = sum(flags)
            if d+k>6:
                continue
            words = list(product((0,1),repeat=d+k))
            def entry(x,y):
                w = (1,0,0,1)
                z = d
                for i,flag in enumerate(flags):
                    w = mm(w, X[(x if i%2==0 else y)[i//2]])
                    if flag:
                        w = mm(w,G[x[z],y[z]])
                        z += 1
                return w[0]+w[3]
            rank = rankdet([[entry(x,y) for y in words] for x in words],p)[0]
            balanced_count = comb(k,k//2) if sum(flags[::2])==sum(flags[1::2]) else 0
            assert rank == len(words)-(1<<(d-2))*balanced_count,(d,flags,rank)
            count += 1
    print("Direct contractions with attached pairs, up to 12 terminals:",count)


def nested():
    """Brute-force contraction at each trivalent vertex, with one repeated tensor."""
    p = 1000003
    X = tensor(p)
    S,T = "S","T"
    P = (S,T)
    tests = [
        ([(S,P),(T,P),S,T],12),
        # The two child slots of (P,P) are distinct. The ordered pair of
        # register values must agree across the branches (four matches).
        ([S,(P,P),T,(P,P),S,T],60),
        ([P,P,P],8),
        ([S,P,P],4),
        ([S,P,T],4),
        ([S,S,P],2),
        ([S,T,T,S,P],8),
        ([S,T,S,T,P],8),
        ([(S,S),T,S,(T,T)],3),
    ]
    def size(branch,c):
        if isinstance(branch,str):
            return int(branch==c)
        return sum(size(w,c) for w in branch)
    def vector(branch,it):
        if isinstance(branch,str):
            return ((1,0),(0,1))[next(it[branch])]
        L,R = [vector(child,it) for child in branch]
        return tuple(sum(z[2*a+b]*L[a]*R[b] for a,b in product((0,1),repeat=2))%p
                     for z in X)
    for core,target in tests:
        rows,cols = [list(product((0,1),repeat=sum(size(t,c) for t in core))) for c in (S,T)]
        def val(x,y):
            it = {S:iter(x),T:iter(y)}
            w = (1,0,0,1)
            for t in core:
                a,b = vector(t,it)
                w = mm(w,tuple((a*u+b*v)%p for u,v in zip(*X)))
            return w[0]+w[-1]
        rank = rankdet([[val(x,y) for y in cols] for x in rows],p)[0]
        assert rank == target,(core,target,rank)
    print("Nested branches, neutral labels, and small reduced cycles:",len(tests))


def inverse_slices():
    """Three consecutive intervals of lengths 3,n-5,2 in the cofactor formula."""
    p = 1000003
    for n in (8,10,12):
        weights = [tuple(rng.randrange(1,p) for _ in range(4)) for _ in range(n)]
        X = [((a,b,0,0),(0,0,c,d)) for a,b,c,d in weights]
        assert verify(X,p)==1<<(n//2)
        G = dual(X,p)
        a,b,c,d = weights[-2]
        det = a*d-b*c
        sharp = [det*v for v in (d,-c,-b,a)]
        circle = [b*c*d,a*c*d,a*b*d,a*b*c]
        def inv(vs):
            return [pow(v,-1,p) for v in vs]
        def val(label):
            x = int(label[::2],2)
            y = int(label[1::2],2)
            return G[y][x]
        def section(t):
            return [[sum(t[u]*val(f"{i:03b}{j:0{n-5}b}{u:02b}") for u in range(4))
                     for j in range(1<<(n-5))] for i in range(8)]
        ranks = [rankdet(section(t),p)[0] for t in
                 ([1,1,1,1],inv(sharp),inv(circle),[1,0,0,0])]
        assert ranks==[8,6,6,4],(n,ranks)
        print("Three-interval slices of the scaled inverse,",n,"sites:",*ranks)


def comb_weights():
    """Independent integral propagation of both coordinates in Corollary 6.3."""
    L,R,P = (3,1,2,1),(5,2,2,1),(2,1,1,1)
    def tr(M):
        return (M[0],M[2],M[1],M[3])
    A,B,J,K = mm(tr(L),P),mm(tr(R),P),mm(tr(P),P),mm(tr(R),L)
    def mv(M,x):
        return (M[0]*x[0]+M[1]*x[1], M[2]*x[0]+M[3]*x[1])
    words = [(1,0),(0,1)]
    for s in range(1,11):
        lambdas = set()
        for v in words:
            x,y = mv(J,v)
            a,b,c,d = mm(mm(K,(x,0,0,y)),K)
            lambdas.add(Fraction(a*b*c*d,(a*d-b*c)**2))
        assert len(lambdas) == 2**s
        words = [(A[t]*a,A[t+2]*b) for t in (0,1) for a,b in map(lambda v:mv(B,v),words)]
    print("Distinct rational weights in two combs, sizes 1 through 10: 2046")


if __name__ == "__main__":
    arbitrary()
    orientations()
    sharing()
    special()
    attached()
    inverse_slices()
    nested()
    comb_weights()
    print("All checks passed.")

