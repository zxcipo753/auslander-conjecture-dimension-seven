#!/usr/bin/env python3
"""Finite exact checks accompanying Auslander's conjecture in dimension seven. Only the Python standard library is used."""
from fractions import Fraction as Q
from itertools import combinations, product

def check(ok, msg):
    if not ok:
        raise ValueError(msg)

def matrix(entries, n=7):
    a = [[0]*n for _ in range(n)]
    for (i,j), x in entries.items():
        a[i-1][j-1] = x
    return a

def transpose(a):
    return list(map(list,zip(*a)))

def mul(a,b):
    cols = transpose(b)
    return [[sum(c*d for c,d in zip(r,s)) for s in cols] for r in a]

def scale(c,a):
    return [[c*u for u in r] for r in a]

def add(a,b):
    return [[x+y for x,y in zip(r,s)] for r,s in zip(a,b)]

def bracket(a,b):
    return add(mul(a,b), scale(-1,mul(b,a)))

def flat(a):
    return [v for row in a for v in row]

def rank(rows):
    a = [list(map(Q,r)) for r in rows]
    i = 0
    for j in range(len(a[0])):
        k = next((k for k in range(i,len(a)) if a[k][j]),None)
        if k is None:
            continue
        a[i],a[k] = a[k],a[i]
        piv = a[i][j]
        a[i] = [u/piv for u in a[i]]
        for k in range(i+1,len(a)):
            v = a[k][j]
            if v:
                a[k] = [u-v*w for u,w in zip(a[k],a[i])]
        i += 1
    return i

def diag(vals):
    return [[v if i==j else 0 for j in range(len(vals))] for i,v in enumerate(vals)]

def g2():
    # The ordered weights are 2a+b, a+b, a, 0, -a, -a-b, -2a-b.
    w = [(2,1),(1,1),(1,0),(0,0),(-1,0),(-1,-1),(-2,-1)]
    A = matrix({(1,2):1,(3,4):1,(4,5):1,(6,7):1})
    B = matrix({(2,3):1,(5,6):1})
    a = matrix({(2,1):1,(4,3):2,(5,4):2,(7,6):1})
    b = transpose(B)
    O = matrix({})
    hp, hq = bracket(A,a),bracket(B,b)
    check(hp==diag([2*i-3*j for i,j in w]),'short coroot')
    check(hq==diag([-i+2*j for i,j in w]),'long coroot')
    for i,H in enumerate([hp,hq]):
        for j,(e,f) in enumerate([(A,a),(B,b)]):
            m = [[2,-3],[-1,2]][i][j]
            check(bracket(H,e)==scale(m,e) and bracket(H,f)==scale(-m,f),'Cartan action')
            check(bracket(e,[a,b][i])==([hp,hq][i] if i==j else O),'mixed brackets')
    for x,y in [(A,B),(a,b)]:
        check(bracket(y,bracket(y,x))==O,'long Serre relation')
        check(bracket(x,bracket(x,bracket(x,bracket(x,y))))==O,'short Serre relation')
    J = matrix({(i,8-i):(-1)**i for i in range(1,8)})
    for x in [A,B,a,b]:
        check(add(mul(transpose(x),J),mul(J,x))==O,'invariant form')
    C = bracket(A,B)
    D = bracket(A,C)
    E = bracket(A,D)
    F = bracket(B,E)
    pos = [A,B,C,D,E,F]
    check(rank([flat(m) for m in pos])==6,'positive root spaces')
    expected = {(0,1):C, (0,2):D, (0,3):E, (1,4):F, (2,3):scale(-1,F)}
    for i,j in combinations(range(6),2):
        check(bracket(pos[i],pos[j])==expected.get((i,j),O),'nilpotent brackets')
    check(C==matrix({(1,3):1,(2,4):-1,(4,6):1,(5,7):-1}),'C')
    check(D==matrix({(1,4):-2,(2,5):1,(3,6):1,(4,7):-2}),'D')
    check(F==matrix({(1,6):-3,(2,7):-3}),'F')
    print('G2: Chevalley-Serre relations, invariant form and all 15 positive-root brackets OK')
    # All 21 cocycle equations on span(C,D,F). Coordinates are c,d,f.
    # [C,D]=-F, [C,F]=[D,F]=0.
    eq = []
    for blocks in [(scale(-1,D),C,diag([1]*7)),(scale(-1,F),O,C),(O,scale(-1,F),D)]:
        eq += [sum(row,[]) for row in zip(*blocks)]
    r = rank(eq)
    outside = diag([1]*21)[16:21]  # f_3 through f_7
    check(rank(eq+outside)==r, 'a possible central value outside im F')
    check(rank(eq+diag([1]*21)[14:21])==r+2,'lost a central coboundary')
    check(rank(F)==2,'central rank')
    # Map F onto its complete two-dimensional image, independently of the linear solve.
    check(F[0][5]==F[1][6]==-3,'central pivots')
    print(f'Heisenberg: rank {r} in 21 variables, possible central values = im F (dimension 2)')
    # A line in a split Cartan can kill at most one positive root.
    roots = [(1,0),(0,1),(1,1),(2,1),(3,1),(3,2)]
    for (x,y),(p,q) in combinations(roots,2):
        check(x*q!=y*p,'proportional positive roots')
    check(all(sum(x+y for x,y in s)>0 for k in range(1,7) for s in combinations(roots,k)),
          'zero sum of nonempty subset')
    print('G2: 15 pairs of root lines and 63 nonempty sums OK')


def det(a):
    if len(a)==1:
        return a[0][0]
    return sum((-1)**i * c * det([row[:i]+row[i+1:] for row in a[1:]])
               for i,c in enumerate(a[0]) if c)

triples = list(combinations(range(7),3))
def volume(rows):
    return [det([rows[i] for i in t]) for t in triples]

def frame(cols):
    # Columns (signed positive basis vector, corresponding negative basis vector).
    return [[(1 if j>0 else -1)*int(abs(j)==i+1) for j in cols] for i in range(4)]+diag([1]*3)

def pairing(x,y):
    return sum((1 if i<4 else -1)*u*v for i,(u,v) in enumerate(zip(x,y)))

def signed_normal(p,r):
    out = [0]*7
    for u,a in zip(triples,p):
        if a==0:
            continue
        for v,b in zip(triples,r):
            if b==0 or set(u)&set(v):
                continue
            k, = set(range(7))-set(u)-set(v)
            perm = u+v+(k,)
            parity = sum(perm[i]>perm[j] for i,j in combinations(range(7),2))
            out[k] += a*b*(-1)**(parity+(k>=4))
    return out

def boost(a):
    m=diag([1]*7)
    for i,t in enumerate(map(Q,a)):
        m[i][i]=m[i+4][i+4]=(t+1/t)/2
        m[i+4][i]=m[i][i+4]=(t-1/t)/2
    return m

def top(rows,r):
    # Exact leading coefficient of the Pluecker vector of a boosted frame.
    # In each of r blocks the positive exponent term is a rank-one projection.
    # Inclusion-exclusion retains the monomials containing each projection.
    out=[0]*35
    for mask in product([0,1],repeat=r):
        m=diag([1]*7)
        for i,c in enumerate(mask):
            for j,k in product((i,i+4),repeat=2):
                m[j][k]=Q(c,2)
        p=volume(mul(m,rows))
        out=[a+(-1)**(r-sum(mask))*b for a,b in zip(out,p)]
    return out

def summed(vectors):
    return [sum(z) for z in zip(*vectors)]

def orthogonal_tests():
    from itertools import permutations
    P=[frame([i*x for i,x in zip(p,sign)])
       for p in permutations(range(1,5),3) for sign in product([1,-1],repeat=3)]
    J=diag([1]*4+[-1]*3)
    for f in P:
        check(mul(transpose(f),mul(J,f))==matrix({},3),'graph is not null')
    pl=[volume(f) for f in P]
    check(rank(pl)==35,'failure to span exterior power')
    print('SO(4,3): 192 oriented null frames span all 35 exterior coordinates')
    b=boost([Q(9,4),Q(5,2),7])
    check(mul(transpose(b),mul(J,b))==J,'boost not isometric')
    seen=0
    for f,p in zip(P,pl):
        r=pl[13]
        w=signed_normal(p,r)
        check(signed_normal(r,p)==[-v for v in w],'alternation')
        if any(w):
            seen+=1
            check(pairing(w,w)>0,'normal sign')
            check(all(pairing(y,w)==0 for y in transpose(f)+transpose(P[13])),'orthogonality')
            lhs=signed_normal(volume(mul(b,f)),volume(mul(b,P[13])))
            check(lhs==flat(mul(b,transpose([w]))),'equivariance')
    check(seen>0,'empty transverse test')
    print(f'SO(4,3): {seen} transverse tests of the normal, its sign and equivariance')
    full=summed(pl)
    t={r:[top(f,r) for f in P] for r in [1,2,3]}
    ranks=[rank(t[r]) for r in [1,2,3]]
    check(ranks==[10,3,1],'wrong Cartan limit ranks')
    print('One, two, three diverging slots: limiting exterior ranks',*ranks)
    for r in [2,3]:
        for i in range(192):
            x=summed([t[r][i],t[r][(13*i+7)%192],t[r][(17*i+3)%192],summed(t[r])])
            y=summed([pl[(19*i+37)%192],pl[(11*i+8)%192],full])
            w=signed_normal(x,y)
            check(all(w[j]==w[4+j] for j in range(r)),'not orthogonal to E')
            check(pairing(w,w)>=0 and (r<3 or pairing(w,w)>0),'causal sign calculation')
    print('384 exact nonnegative norm tests for two or three diverging slots')
    # Explicit failure of the nonnegative norm assertion for one diverging slot.
    f,h=frame([-2,-1,3]),frame([4,-1,-3])
    a=summed([volume(f),volume(h)])
    b=summed([top(f,1),top(h,1)])
    w=signed_normal(b,a)
    check(w==[2,0,0,0,2,-2,0] and pairing(w,w)==-4,'one-slot example')
    print('One diverging slot: exact timelike example',list(map(int,w)),'norm squared',int(pairing(w,w)))


def inv(a):
    n=len(a)
    t=[list(map(Q,x+y)) for x,y in zip(a,diag([1]*n))]
    for i in range(n):
        k=next(k for k in range(i,n) if t[k][i])
        t[i],t[k]=t[k],t[i]
        d=t[i][i]
        t[i]=[u/d for u in t[i]]
        for k in range(n):
            if k!=i and t[k][i]:
                d=t[k][i]
                t[k]=[u-d*v for u,v in zip(t[k],t[i])]
    return [x[n:] for x in t]

def mv(a,x):
    return [sum(u*v for u,v in zip(r,x)) for r in a]

def dot(x,y):
    return sum(u*v for u,v in zip(x,y))

pairs4=list(combinations(range(4),2))
def ext2(x,y):
    return [x[i]*y[j]-x[j]*y[i] for i,j in pairs4]

def ext2m(a):
    c=transpose(a)
    return transpose([ext2(c[i],c[j]) for i,j in pairs4])

def so33():
    # The wedge pairing on Lambda^2 R^4, in lexicographic order.
    J=matrix({(i,7-i):s for i,s in enumerate([1,-1,1,1,-1,1],1)},6)
    I=diag([1]*6)
    def pair(x,y):
        return dot(x,mv(J,y))
    g=diag([1]*4)
    h=[[1,1,1,1],[1,2,3,4],[1,4,9,16],[1,8,27,64]]
    h[3]=[Q(x,12) for x in h[3]]
    check(det(h)==1,'determinant of frame h')
    u,_,_,v=transpose(g)
    w,_,_,y=transpose(h)
    phi,_,_,psi=inv(g)
    rho,_,_,tau=inv(h)
    ep=ext2(u,w)
    em=mv(J,ext2(phi,rho))
    Cg=Q(dot(psi,w)*dot(phi,u)*dot(rho,v),dot(psi,v))
    Ch=Q(dot(tau,u)*dot(rho,w)*dot(phi,y),dot(tau,y))
    check(Cg!=0 and Ch!=0 and pair(ep,em)!=0,'degenerate test frame')
    for a in (g,h):
        check(mul(mul(transpose(ext2m(a)),J),ext2m(a))==J,'split form')
    # Positive family exponents 5,1,-2,-4, signed weak exponent 1.
    def act(a,m):
        return ext2m(mul(mul(a,diag([Q(2)**(m*i) for i in [5,1,-2,-4]])),inv(a)))
    def negproj(a):
        k=ext2m(a)
        return mul(mul(k,diag([0,0,0,1,1,1])),inv(k))
    def minus(x,y):
        return [a-b for a,b in zip(x,y)]
    def diff(a,b):
        return add(a,scale(-1,b))
    M0=diff(negproj(h),negproj(g))
    check(rank(M0)==4 and not any(mv(M0,ep)+mv(M0,em)),'limiting kernel')
    p=[3,2,-1,1,4,7]
    q=[-5,-2,3,4,6,2]
    N=pair(p,ep)*pair(q,em)-pair(q,ep)*pair(p,em)
    check(N!=0,'zero offset determinant')
    for m,n in ((48,96),(96,48)):
        A=act(g,m)
        H=act(h,n)
        M=diff(inv(diff(A,I)),inv(diff(H,I)))
        check(add(mul(transpose(M),J),mul(J,M))==matrix({},6),'skew Cayley difference')
        chi=pair(em,mv(M,ep))
        leading=Q(Cg,2**m)-Q(Ch,2**n)
        check(abs(chi/leading-1)<Q(1,10**10),'weak leading term')
        z=mv(inv(M),[-x for x in p])
        # p_h=q_h=0. The two affine powers with fixed points p and 0
        # take the same x to y0, and their vertical displacement difference
        # is computed both by direct substitution and by (13).
        x=mv(inv(diff(H,I)),z)
        y0=mv(H,x)
        check(y0==summed([p,mv(A,minus(x,p))]) and z==minus(y0,x),'common output')
        c=minus(q,mv(A,q))
        dy=m*3+pair(c,mv(A,minus(x,p)))-n*2
        check(dy==m*3-n*2+pair(q,z),'central increment')
        check(abs(dy*leading/N-1)<Q(1,10**7),'signed residue in (13)')
    print('SO(3,3): exact Cayley kernel, skew identity, two large-power residues and vertical shifts OK')
    # All sign assignments on four flags with nonzero cross evaluations.
    entries=[(i,j) for i in range(4) for j in range(4) if i!=j]
    count=0
    for signs in product([-1,1],repeat=len(entries)):
        s=dict(zip(entries,signs))
        C=lambda i,j:s[i,j]*s[j,i]
        cg=s[0,2]*s[1,0]*s[3,1]*s[0,1]
        ch=s[2,0]*s[3,2]*s[1,3]*s[2,3]
        check(cg*ch==C(0,1)*C(1,3)*C(3,2)*C(2,0),'cycle signs')
        if len({C(i,j)*C(j,k)*C(k,i) for i,j,k in combinations(range(4),3)})>1:
            continue
        kappa=C(0,1)*C(1,2)*C(2,0)
        ts=[1]+[kappa*C(0,i) for i in range(1,4)]
        check(all(C(i,j)==kappa*ts[i]*ts[j] for i,j in entries),'sign switching')
        count+=1
    print('SO(3,3): 4096 sign tables checked,',count,'with constant triangle sign')
    # Quaternionic triple, including the signs of multiplication.
    units=[
        matrix({(1,2):-1,(2,1):1,(3,4):-1,(4,3):1},4),
        matrix({(1,3):-1,(2,4):1,(3,1):1,(4,2):-1},4)]
    units+=[mul(*units)]
    for i,x in enumerate(units):
        check(transpose(x)==scale(-1,x),'imaginary unit not skew')
        for j,y in enumerate(units):
            check(add(mul(x,y),mul(y,x))==diag([-2*int(i==j)]*4),'quaternion identity')
    print('SO(3,3): quaternionic skew and anticommutation identities OK')


def wall_tests():
    # Diagonal boost in rational Witt coordinates. The form pairs e and f,
    # and the remaining space has signature (3,2).
    e,f=0,1
    I=diag([1]*7)
    J=diag([0,0,1,1,1,1,-1])
    J[e][f]=J[f][e]=1
    H=[2, Q(1,2), 1, 1, 1]
    # Use Witt coordinates also on the first two residual axes.
    J[2][2]=J[3][3]=0
    J[2][3]=J[3][2]=1
    t=Q(11)
    D=diag([t,1/t]+H)
    check(mul(transpose(D),mul(J,D))==J,'Witt isometry')
    # Compare the Laurent coefficient extracted at degree one with (28).
    # Each basis term is a single monomial. Row vectors here represent
    # the coordinate lists of the vectors wedged in the stated order.
    exps=[1,-1,0,0,0,0,0]
    coeff=[1,1]+H
    count=nonzero=0
    for i in range(7):
        for p in triples:
            if i in p:
                continue
            q=sorted(set(range(7))-set(p)-{i})
            k=int(i==e)+sum(exps[j] for j in p)
            d=det([I[j] for j in (i,)+p+tuple(q)])
            for j in p:
                d*=coeff[j]
            check(k<=1,'unexpected higher power')
            actual=d if k==1 else 0
            Y=e not in p and f not in p
            U=e in p and f not in p
            predicted=d if ((i==e and Y) or (i!=e and U)) else 0
            check(actual==predicted,'wall formula (28)')
            count+=1
            nonzero+=bool(actual)
    check((count,nonzero)==(140,50),'monomial counts')
    # Null three-planes containing f at h=0. A null rotation takes
    # f to f+h*m-h^2*e/2 with m of norm one, fixing the residual plane.
    # Use two residual null vectors orthogonal to m.
    m=4
    y=I[2]
    z=summed([I[5],I[6]])
    for h in [Q(1,3),Q(-1,3),Q(1,16),Q(-1,16)]:
        v=summed([I[f],[h*x for x in I[m]],[-h*h*x/2 for x in I[e]]])
        P=transpose([v,y,z])
        check(mul(transpose(P),mul(J,P))==matrix({},3),'rotated null plane')
        p=dict(zip(triples,volume(P)))
        check(p[0,2,5]==-h*h/2 and p[2,4,5]==-h,'quadratic U and linear Y')
    print('Wall: 140 exterior monomials, 50 leading terms and four null rotations OK')
    # Degree at most two in each of delta, alpha, beta, gamma
    # separately. Three values in each variable suffice by interpolation.
    for delta,alpha,beta,gamma in product([-1,0,1],repeat=4):
        col=transpose([[alpha,beta,gamma]])
        gram=add(diag([delta**2,1,1]),scale(-1,mul(col,transpose(col))))
        check(det(gram)==delta**2*(1-beta**2-gamma**2)-alpha**2,'middle Gram determinant')
    print('Wall: middle Gram identity on a 3^4 interpolation grid OK')
    # On the overlap, projection to t-perp makes the first and last
    # lines dependent precisely when t_2 vanishes.
    for v in product(range(-3,4),repeat=3):
        a=dot(v,v)
        if not a:
            continue
        p=[[a*int(j==k)-v[k]*v[j] for j in range(3)] for k in (0,2)]
        check(det(p+[list(v)])==-a*a*v[1],'projected line determinant')
    # In orthonormal split coordinates, verify the negative compression
    # and the two-sided norm test. Exact finite scalings allow simultaneous
    # escape in one, two or three slots.
    for s in ([29,1,1],[41,7,1],[61,9,4]):
        g=boost(s)
        D=mul(g,transpose(g))
        A=[row[4:] for row in D[4:]]
        check(A==diag([(Q(k)**2+Q(1,k)**2)/2 for k in s]),'negative compression')
        w=[0]*4+[1,-3,7]
        v=mv(inv(g),w)
        check(dot(v,v)==dot(w,mv(D,w)),'inverse metric on negative space')
    print('Wall: 342 projection determinants and three negative compressions OK')


def family_tests():
    # A null input line f and the inverse rank-one Cartan coefficient.
    I=diag([1]*7)
    f=[1,0,0,0,-1,0,0]
    T=scale(Q(1,2),mul(transpose([f]),[f]))
    def rotated(i,j):
        x=diag([1]*7)
        x[i][i]=x[j][j]=Q(3,5)
        x[i][j]=Q(-4,5)
        x[j][i]=Q(4,5)
        return x
    group=[I,rotated(0,2),rotated(4,6),boost([3,5,7]),
           mul(rotated(0,3),boost([Q(4,3),Q(7,2),Q(3,2)]))]
    J=diag([1]*4+[-1]*3)
    for h in group:
        check(mul(transpose(h),mul(J,h))==J,'frame group')
        line=mv(h,f)
        for k in group:
            # For g(s) = boost(s,2,3), the inverse is s*T + B + C/s.
            # Extract the coefficient after changing both frame lifts.
            def quadratic(s):
                return scale(s,mul(h,mul(boost([Q(1,s),Q(1,2),Q(1,3)]),inv(k))))
            leading=scale(Q(1,2),add(add(quadratic(1),quadratic(3)),scale(-2,quadratic(2))))
            check(leading==mul(h,mul(T,inv(k))),'inverse chart coefficient')
            check(rank([line]+transpose(leading))==rank(leading)==1,'changed line label')
            w=mv(inv(h),[0,0,0,0,2,3,5])
            a=mv(transpose(mul(h,k)),mv(h,w))
            b=mv(inv(k),w)
            check(dot(a,a)==dot(b,b),'moving negative norm identity')
    print('Family: 25 two-frame changes, limiting inverse lines and moving negative norms OK')
    # Verify the incidence condition used for the two derivative signs.
    # The ten basis volumes of f wedge Lambda^2 W have common kernel R f
    # under wedging by one vector.
    vols=[volume(transpose([f,I[i],I[j]])) for i,j in combinations([1,2,3,5,6],2)]
    check(rank(vols)==10,'inverse volume space')
    normals=[signed_normal(v,base) for v in vols for base in diag([1]*35)]
    check(rank(normals)==6 and all(pairing(f,n)==0 for n in normals),'common line')
    print('Family: common incidence kernel of ten inverse exterior coordinates is the null line')
    # Derivative of a compact frame rotation and of its inverse.
    # For v -> k(s)v rotate in the (0,3)-plane by twice arctan(s).
    # On decomposable volumes the two moving rows occur together only
    # through their constant two-row determinant, so multiplying by
    # 1+s^2 leaves a quadratic polynomial.
    X=matrix({(1,4):-2,(4,1):2})
    def rot(s):
        R=diag([1]*7)
        R[0][0]=R[3][3]=Q(1-s*s,1+s*s)
        R[3][0]=Q(2*s,1+s*s)
        R[0][3]=-R[3][0]
        return R
    for i,j in combinations([1,2,3,5,6],2):
        basis=[f,I[i],I[j]]
        rule=summed([volume(transpose([mv(X,v) if a==k else v
                     for k,v in enumerate(basis)])) for a in range(3)])
        for direction in (-1,1):
            def value(s):
                return volume(mul(rot(direction*s),transpose(basis)))
            slope=[a-b for a,b in zip(value(1),value(-1))]
            check(slope==[direction*a for a in rule],'opposed exterior derivatives')
    print('Family: 20 exterior derivative identities in opposite frame rotations OK')
    # Finite samples of the obstruction to dependent projections.
    for n0,n1,t0,t1 in product(range(-4,5),repeat=4):
        total=n0*t0+n1*t1
        if total>0 and 2*abs(n1*t1)<=total:
            check(4*n0*t0>=total,'dependent projections outside exceptional set')
    for dim in (3,5,7):
        # Gram determinant checks in the larger middle space.
        beta=[Q(i,dim*dim) for i in range(1,dim+1)]
        col=transpose([beta])
        delta=Q(1,3)
        gram=add(diag([delta**2]+[1]*(dim-1)),scale(-1,mul(col,transpose(col))))
        def elimination_det(a):
            a=[r[:] for r in a]
            d=1
            for j in range(len(a)):
                d*=a[j][j]
                check(d!=0,'unexpected zero pivot on Gram sample')
                for k in range(j+1,len(a)):
                    c=a[k][j]/a[j][j]
                    a[k]=[u-c*v for u,v in zip(a[k],a[j])]
            return d
        check(elimination_det(gram)==delta**2*(1-dot(beta[1:],beta[1:]))-beta[0]**2,
              'larger middle Gram determinant')
    print('Family: threshold arithmetic and middle Gram samples for q = 3, 5, 7 OK')


def flag_tests():
    # In signature (4,3), take a quarter turn of the first positive axis
    # into the fourth. The two rank-one exterior projections are Euclidean.
    ph = volume(frame([1, 2, 3]))
    moved = frame([4, 2, 3])
    pa = volume(moved)
    qh = volume(frame([-1, -2, -3]))
    image = [Q(dot(pa, ph), dot(pa, pa))*v for v in pa]
    check(rank([image, ph]) == 2, 'the moving output differs from the test plane')
    check(image == [Q(v, 2) for v in pa] and any(signed_normal(image, qh)),
          'transverse image of the rank-one exterior projection')
    check(Q(dot(ph, image), dot(ph, ph)) == Q(1, 4), 'nonzero trace')
    neg = triples.index((4, 5, 6))
    for m in range(1, 10):
        s = 2**m
        h = boost([s, Q(9, 5)**m, Q(3, 2)**m])
        p = volume(mul(h, moved))
        den = p[neg] / Q(27, 5)**m
        check(den == (1 + Q(1, s*s))/2 and den >= Q(1, 2),
              'normalized negative projection')
        # In graph coordinates the first positive column has entries
        # (s^2-1)/(s^2+1) and 2s/(s^2+1) in rows 1 and 4.
        incoming = frame([1, 2, 3])
        incoming[0][0] = Q(s*s-1, s*s+1)
        incoming[3][0] = Q(2*s, s*s+1)
        check([x / p[neg] for x in p] == volume(incoming), 'moving input plane')
    print('SO(4,3): transverse output, trace and normalized input for nine powers OK')

    # In the complete flag example the leading rows for a are 1,2,3,4.
    # The order for b swaps the two middle indices.
    Id = diag([1]*4)
    f = [[1,0,0,0], [0,1,1,0], [0,1,2,0], [0,0,0,1]]
    def minor(A, rows, cols):
        return det([[A[i][j] for j in cols] for i in rows])
    a_order, b_order = [0,1,2,3], [0,2,1,3]
    for j in (1, 2, 3):
        check(minor(f, a_order[:j], b_order[:j]) != 0, 'insertion minor')
        check((minor(Id, b_order[:j], a_order[:j]) == 0) == (j == 2),
              'only the middle closing minor vanishes')
    for R in map(Q, [2, 4, 8, 16, 32]):
        a = diag([R**i for i in (6,1,-3,-4)])
        b = diag([R**i for i in (6,-3,1,-4)])
        prod = mul(a, mul(f, b))
        check(prod[0][0] == R**12 and prod[3][3] == R**(-8), 'outer entries')
        check(prod[1][1]+prod[2][2] == 3*R**(-2) and
              minor(prod, [1,2], [1,2]) == R**(-4), 'middle characteristic polynomial')
    print('SL(4): six minors and five middle block characteristic polynomials OK')



if __name__ == '__main__':
    g2()
    orthogonal_tests()
    so33()
    wall_tests()
    family_tests()
    flag_tests()
    print('PASS. These finite computations do not verify the analytic or topological arguments.')
