#!/usr/bin/env python3
"""Exact local checks. Run with Python and SymPy, redirect stdout to JSON."""
import json
from itertools import product, combinations, combinations_with_replacement, permutations
from functools import cache
import sympy as s

passed, rejected = {}, {}
def zero(label, terms, reduce=s.expand):
    n=0
    for x in terms:
        n+=1
        if reduce(x)!=0: raise AssertionError((label,reduce(x)))
    if not n: raise AssertionError(label)
    passed[label]=n
def catch(label,x):
    y=s.factor(x)
    if y==0 or y.has(s.Float): raise AssertionError(label)
    rejected[label]=str(y)
I=range(4)
def idx(n): return product(I,repeat=n)
def sky():
    u,v=s.symbols("u v")
    x=s.symbols("a b c d")
    a,b,c,d=x
    Z,Y,W,H=s.symbols("Z Y W H")
    inc={Z:b-u*a,Y:d-u*c,W:c-v*a,H:d-v*b}
    t=Y-v*Z-H+u*W
    n=(1,u,v,u*v)
    def parts(q):
        for m in s.Add.make_args(s.expand(q)):
            k=m.as_powers_dict()
            yield m,k[u],k[v],k[Z]+k[Y],k[W]+k[H]
    # Square oriented h0 + v1 - h1 - v0. Solve delta e = t^3 z.
    def split(q):
        e=[0]*4
        for m,i,j,k,l in parts(q):
            if j>=0: e[0]+=m
            elif i<=-k: e[1]+=m
            elif j<=-l: e[2]-=m
            elif i>=0: e[3]-=m
            else: raise AssertionError(m)
        return e
    def recover(e):
        h,r,g,l=[s.expand(s.sympify(y).subs(inc)) for y in e]
        p=-sum(m for m,i,j,_,_ in parts(h) if i>0)-sum(m for m,i,j,_,_ in parts(l) if i==0 and j>0)
        patches=[p,p+h,p+l,p+h+r]
        for j,q in enumerate(patches):
            for m,U,V,_,_ in parts(q):
                if (-1)**(j%2)*U<0 or (-1)**(j//2)*V<0: raise AssertionError(m)
        D=lambda q:s.expand(sum(f*s.diff(q,z) for z,f in zip(x,n)))
        N=D(p)
        A=[s.expand(N).coeff(u,i).coeff(v,j) for i,j in [(0,0),(1,0),(0,1),(1,1)]]
        yield_checks=[h+r-g-l,N-sum(w*f for w,f in zip(A,n))]+[D(q)-N for q in patches[1:]]
        J=[sum((-1)**(i in (1,2))*s.diff(s.diff(A[j],x[i])-s.diff(A[i],x[j]),x[3-i]) for i in I) for j in I]
        return A,J,yield_checks
    # Multiplication by t^2 on the only surviving degree-two cohomology.
    M=[]
    for i,j in product((1,2),repeat=2):
        m=s.expand(t**2/u**i/v**j).coeff(u,-1).coeff(v,-1)
        M.append([m.coeff(z).coeff(w) for z,w in product((Z,Y),(W,H))])
    zero('Lower lift uniqueness on cubic jets',[s.Matrix(M).rank()-4])
    rows=[]; check=[]; currents=[]
    for i,j in product((1,2),repeat=2):
        q=t**3/u**i/v**j
        e=split(q)
        A,J,test=recover(e)
        check.extend([e[0]+e[1]-e[2]-e[3]-q]+test)
        currents.append(J)
        rows.append(A)
    U,V=s.symbols("U V")
    zero('Serre kernel on null directions',(sum(a*b for a,b in zip(J,n))+
        12*s.expand((U-u)*(V-v)/U**i/V**j).coeff(U,-1).coeff(V,-1)
        for (i,j),J in zip(product((1,2),repeat=2),currents)))
    for z,y,w,h in [(Z,Y,u,True),(W,H,v,False)]:
        for i,j in product((1,2),I):
            m=z**j*y**(3-j)/w**i
            A,J,test=recover([m,0,m,0] if h else [0,m,0,m])
            check.extend(J+test)
            rows.append(A)
    zero("Cubic obstruction residue normalization",list(s.Matrix(currents)-s.Matrix([[0,0,0,-12],[0,12,0,0],[0,0,12,0],[-12,0,0,0]])))
    zero('Cubic sky edge descent and ambient kernel',check)
    basis=[x[i]*x[j] for i,j in combinations_with_replacement(I,2)]
    rows.extend([[s.diff(m,z) for z in x] for m in (s.prod(q) for q in combinations_with_replacement(x,3))])
    matrix=s.Matrix([[s.Poly(p,*x).coeff_monomial(m) for p in A for m in basis] for A in rows])
    zero('Quadratic potentials with gauges span',[matrix.rank()-40])

# Free associative words. A block is (shifted degree, momentum, coefficients).
pairs=list(combinations(I,2))
def two(B,i,j):
    return 0 if i==j else B[pairs.index((i,j))] if i<j else -two(B,j,i)
def wedge(x,y): return tuple(x[i]*y[j]-x[j]*y[i] for i,j in pairs)
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def con(x,B): return tuple(sum(x[i]*two(B,i,j) for i in I) for j in I)
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def neg(x): return tuple(-a for a in x)
def shift(x,f): return (x[0],x[1],f(x[2]))
def plus(x,y):
    if x is None:return y
    if y is None:return x
    if x[:2]!=y[:2]:raise AssertionError((x,y))
    return x[0],x[1],add(x[2],y[2])
def minus(x): return shift(x,neg) if x else None
def linear(x):
    i,k,X=x
    if i==2:return None
    if i==-1:v=tuple(a*X[0] for a in k)+(0,)*6
    if i==0:v=con(k,X[4:])+add(wedge(k,X),neg(X[4:]))
    if i==1:v=(dot(k,X[:4]),)
    return i+1,k,v
def binary(x,y):
    if not x or not y:return None
    i,k,X=x; j,l,Y=y
    if i+j+1>2:return None
    if i==j==-1:v=(-X[0]*Y[0],)
    elif i==-1:v=tuple(-X[0]*b for b in Y)
    elif j==-1:v=tuple((-1 if i%2 else 1)*a*Y[0] for a in X)
    elif i==j==0:
        v=add(con(X,Y[4:]),neg(con(Y,X[4:])))+wedge(X,Y)
    elif i==0:v=(dot(X[:4],Y[:4])-dot(X[4:],Y[4:]),)
    else:v=(-dot(Y[:4],X[:4])+dot(Y[4:],X[4:]),)
    return i+j+1,add(k,l),v
def inc(x):
    return shift(x,lambda X:X+(wedge(x[1],X) if x[0]==0 else (0,)*6)) if x and x[0] in (0,1) else x
def proj(x):
    if not x or x[0] not in (0,1):return x
    return shift(x,lambda X:X[:4] if x[0]==0 else add(X[:4],con(x[1],X[4:])))
def hom(x):
    return (0,x[1],(0,)*4+neg(x[2][4:])) if x and x[0]==1 else None
def coeff(x):return x[2] if x else (0,)
@cache
def q(block,big=False):
    if None in block:return None
    if big:
        return linear(*block) if len(block)==1 else binary(*block) if len(block)==2 else None
    a=tuple(map(inc,block))
    if len(a)<=2:return proj(q(a,True))
    if len(a)==3:
        return minus(proj(plus(binary(hom(binary(*a[:2])),a[2]),binary(a[0],hom(binary(*a[1:]))))))
    return None
def jac(block,big=False,flip=False):
    acc=None
    for k in range(1,len(block)+1):
        for j in range(len(block)-k+1):
            b=q(block[j:j+k],big)
            if not b:continue
            out=q(block[:j]+(b,)+block[j+k:],big)
            if (sum(x[0] for x in block[:j])+int(flip and 3 in (k,len(block)-k+1)))%2:out=minus(out)
            acc=plus(acc,out)
    return list(map(s.expand,coeff(acc)))
def transfer():
    deg=(-1,0,1,2)
    def sample(j,i,big=False):
        m=1 if i in (-1,2) else 10 if big else 4
        return i,s.symbols(f"k{j}_:4"),s.symbols(f"x{j}_:{m}")
    for i in deg:
        a=sample(0,i,True); b=sample(0,i)
        # homotopy as a total map sends components outside its support to zero
        dh=linear(hom(a)) if hom(a) else None
        hd=hom(linear(a))
        zero('SDR degree '+str(i),coeff(plus(plus(dh,hd),plus(inc(proj(a)),minus(a))))+
             coeff(plus(proj(inc(b)),minus(b)))+coeff(hom(hom(a)))+coeff(proj(hom(a)))+
             coeff(hom(inc(b)))+coeff(plus(linear(inc(b)),minus(inc(q((b,))))))+
             coeff(plus(proj(linear(a)),minus(q((proj(a),))))))
    # independent matrix perturbations on total degree blocks, at zero momentum
    H=s.zeros(22); P=s.zeros(10,22); L=s.zeros(22,10)
    for i,j in enumerate([0,1,2,3,4,11,12,13,14,21]): P[i,j]=L[j,i]=1
    for i in range(6):H[5+i,15+i]=-1
    for name,k,l,f in [('square',0,5,lambda z:z*z),('inclusion',5,11,lambda z:z*L),('projection',1,15,lambda z:P*z)]:
        mut=H.copy();mut[k,l]=1
        zero('Matrix side condition '+name,list(f(H)))
        catch('Broken homotopy '+name,next(a for a in f(mut) if a))
    for big in (True,False):
        for n in range(1,4 if big else 6):
            terms=[]
            for profile in product(deg,repeat=n):
                if not -1<=sum(profile)+2<=2:continue
                block=tuple(sample(j,i,big) for j,i in enumerate(profile))
                terms+=jac(block,big)
            zero(('Auxiliary ' if big else 'Reduced ')+'arity '+str(n),terms)
    m=jac(tuple(sample(j,i) for j,i in enumerate((-1,0,0))),flip=True)
    catch('Reversed cubic vertex',next(x for x in m if x!=0))
    # Compare every word length with the covariant divergence, independently of trees.
    A=tuple(sample(j,0) for j in I)
    for k in (1,2,3):
        X=[a[2] for a in A]
        K=[a[1] for a in A]
        def F(j,size):return wedge(K[j],X[j]) if size==1 else wedge(X[j],X[j+1]) if size==2 else (0,)*6
        J=con(tuple(map(sum,zip(*K[:k]))),F(0,k))
        if k>1:J=add(J,add(con(X[0],F(1,k-1)),neg(con(X[k-1],F(0,k-1)))))
        zero('Current word length '+str(k),add(J,neg(coeff(q(A[:k])))))
    q.cache_clear()

def algebra():
    # Generic curvature operator, removing its four-form and Ricci traces.
    K=s.Matrix(6,6,lambda i,j:s.Symbol(f"K{min(i,j)}{max(i,j)}"))
    def eps(i,j,k,l): return s.LeviCivita(i,j,k,l)
    def delta(i,j):return int(i==j)
    def kul(P,a,b,c,d):
        return delta(a,c)*P[b,d]-delta(a,d)*P[b,c]-delta(b,c)*P[a,d]+delta(b,d)*P[a,c]
    @cache
    def R0(i,j,k,l):
        if i==j or k==l:return s.S.Zero
        return two([two(list(K.row(r)),k,l) for r in range(6)],i,j)
    vol=sum(eps(*a)*R0(*a) for a in permutations(I))/24
    S=s.Matrix(4,4,lambda i,j:sum(R0(a,i,a,j) for a in I))
    P0=(S-s.eye(4)*S.trace()/6)/2
    P=s.Matrix(4,4,lambda i,j:s.Symbol(f"P{min(i,j)}{max(i,j)}"))
    @cache
    def W(a,b,c,d):return s.expand(R0(a,b,c,d)-vol*eps(a,b,c,d)-kul(P0,a,b,c,d))
    @cache
    def R(a,b,c,d):return W(a,b,c,d)+kul(P,a,b,c,d)
    def raw(a,b,c):return s.Symbol(f"Q{a}{min(b,c)}{max(b,c)}")
    v=[sum(raw(i,i,j)-raw(j,i,i) for i in I)/3 for j in I]
    def Q(a,b,c):return raw(a,b,c)+delta(b,c)*v[a]
    def T(a,c,b):return Q(c,a,b)-Q(a,c,b)
    U=s.symbols("u:4")
    H=s.Matrix(4,4,lambda i,j:s.Symbol(f"H{min(i,j)}{max(i,j)}"))
    def L(k,i,j):return delta(k,i)*U[j]+delta(k,j)*U[i]-delta(i,j)*U[k]
    @cache
    def Th(a,c,b):return T(a,c,b)+sum(W(a,c,b,d)*U[d] for d in I)
    zero('Algebraic Bianchi',(R(a,b,c,d)+R(a,c,d,b)+R(a,d,b,c) for a,b,c,d in idx(4)))
    zero('Weyl and Cotton traces',[sum(W(i,a,i,b) for i in I) for a,b in idx(2)]+[sum(T(a,c,a) for a in I) for c in I])
    def transformed(a,c,b):
        # antisymmetrized third derivatives of log scale reduce by curvature
        def Ph(i,j):return P[i,j]-H[i,j]+U[i]*U[j]-delta(i,j)*dot(U,U)/2
        return (T(a,c,b)+sum(R(k,b,c,a)*U[k] for k in I)
                +U[a]*H[c,b]-U[c]*H[a,b]
                -sum((delta(a,b)*H[c,k]-delta(c,b)*H[a,k])*U[k]+L(k,c,b)*Ph(a,k)-L(k,a,b)*Ph(c,k) for k in I))
    zero('Cotton transformation',(transformed(*i)-Th(*i) for i in idx(3)))
    def weight(a,b):
        return sum(T(b,d,a)*U[d] for d in I)+sum(
            W(a,c,b,d)*(U[c]*U[d]-delta(c,d)*dot(U,U)/2)
            -L(d,c,a)*Th(d,c,b)-L(d,c,c)*Th(a,d,b)-L(d,c,b)*Th(a,c,d)
            for c,d in idx(2))
    zero('Bach conformal weight minus two',(weight(*i) for i in idx(2)))
    def div(b):
        return sum(-(R(k,a,a,c)*T(k,c,b)+R(k,c,a,c)*T(a,k,b)+R(k,b,a,c)*T(a,c,k))/2
                   +Q(a,c,k)*W(a,c,b,k) for a,c,k in idx(3))-sum(P[c,d]*T(b,d,c) for c,d in idx(2))
    zero('Bach divergence commutator',(div(b) for b in I))
    def dual(a,b):
        return sum(eps(a,c,i,j)*(-R(k,i,c,j)*P[k,b]-R(k,b,c,j)*P[i,k]
                    +P[c,k]*W(i,j,b,k))/2 for c,i,j,k in idx(4))
    zero('Dual Weyl Bach operator vanishes',(dual(*ab) for ab in idx(2)))
    # Symmetry follows by commuting derivatives of P in antisymmetric part
    zero('Bach symmetry',(sum((R(k,c,c,a)*P[k,b]+R(k,b,c,a)*P[c,k]
                   -R(k,c,c,b)*P[k,a]-R(k,a,c,b)*P[c,k]) for k,c in idx(2)) for a,b in idx(2)))
    spin(W,'General')

def spin(W,label):
    # Tensor-to-spinor isometry over C. W is covariant in a unit frame.
    N=s.Matrix([[1,s.I,0,0],[0,0,1,s.I],[0,0,-1,s.I],[1,-s.I,0,0]])/s.sqrt(2)
    e=s.Matrix([[0,1],[-1,0]])
    G=s.kronecker_product(e,e)
    zero(label+' soldering',list(N*N.T-G))
    @cache
    def C(i,j,k,l):
        return s.expand(sum(N[i,a]*N[j,b]*N[k,c]*N[l,d]*W(a,b,c,d)
              for a,b,c,d in product(*[[z for z in I if N[w,z]] for w in (i,j,k,l)])))
    def code(i,j,prime):return 2*j+i if prime else 2*i+j
    out=[]
    for prime in (False,True):
        @cache
        def psi(i,j,k,l):
            return s.expand(sum((-1)**(a+b)*C(*[code(z,w,prime) for z,w in zip((i,j,k,l),(a,1-a,b,1-b))])
                   for a,b in product(range(2),repeat=2))/4)
        P={x:psi(*x) for x in product(range(2),repeat=4)}
        zero(label+' symmetric spinor '+str(prime),(P[x]-P[tuple(sorted(x))] for x in P))
        out.append(P)
    def ch(i,j,k,l,p):
        x=[divmod(z,2) for z in (i,j,k,l)]
        a,b,c,d=[w[1-p] for w in x]
        return e[a,b]*e[c,d]*out[p][tuple(w[p] for w in x)]
    zero(label+' spinor reconstruction',(C(*x)-ch(*x,0)-ch(*x,1) for x in idx(4)))
    # Verify the two chiral summands are the Hodge projections.
    @cache
    def dualC(i,j,k,l):
        return s.expand(sum(N[i,a]*N[j,b]*N[k,c]*N[l,d]*s.LeviCivita(a,b,m,n)*W(m,n,c,d)
              for a,b,m,n in permutations(I) for c,d in idx(2)
              if N[i,a] and N[j,b] and N[k,c] and N[l,d])/2)
    for sign in (1,-1):
        if all(s.expand(dualC(*x)-sign*(ch(*x,0)-ch(*x,1)))==0 for x in idx(4)):break
    else: raise AssertionError("Hodge projection")
    zero(label+' Hodge split',(dualC(*x)-sign*(ch(*x,0)-ch(*x,1)) for x in idx(4)))
    # Ordered independent derivative slots, including the algebraic Schouten term.
    M=s.Matrix(4,4,s.symbols('m:16'))
    up=G*M*G
    for p in (0,1):
        def diff(i,j):
            a,h=divmod(i,2); b,l=divmod(j,2)
            if p:a,h,b,l=h,a,l,b
            lhs=sum(up[c,d]*ch(i,c,j,d,p) for c,d in idx(2))
            rhs=sum(e[k,r]*e[w,t]*M[code(r,h,p),code(t,l,p)]*out[p][a,k,b,w]
                    for k,w,r,t in product(range(2),repeat=4))
            return lhs-rhs
        zero(label+' spinor operator '+str(p),(diff(*x) for x in idx(2)))
    return [s.factor(P[0,0,1,1]) for P in out]

def gravity():
    r,z=s.symbols("r z",positive=True)
    f=s.Function("f")(r); o=s.Function("o")(r)
    x=(s.Symbol('time'),r,z,s.Symbol('angle'))
    g=[o**2*v for v in (f,1/f,r**2/(1-z**2),r**2*(1-z**2))]
    def simp(q):return s.factor(q) if q!=0 else s.S.Zero
    def d(i,q):return s.diff(q,x[i])
    @cache
    def G(i,j,k):
        return simp((int(i==k)*d(j,g[i])+int(i==j)*d(k,g[i])-int(j==k)*d(i,g[j]))/(2*g[i]))
    @cache
    def R(a,b,c,d0):
        return simp(g[a]*(d(c,G(a,d0,b))-d(d0,G(a,c,b))+sum(G(a,c,i)*G(i,d0,b)-G(a,d0,i)*G(i,c,b) for i in I)))
    Ric=s.Matrix(4,4,lambda i,j:simp(sum(R(k,int(i),k,int(j))/g[k] for k in I)))
    scal=simp(sum(Ric[i,i]/g[i] for i in I))
    P=(Ric-s.diag(*g)*scal/6)/2
    S=(Ric-s.diag(*g)*scal/4).applyfunc(simp)
    @cache
    def W(a,b,c,l):
        return simp(R(a,b,c,l)-g[a]*(int(a==c)*P[b,l]-int(a==l)*P[b,c])+g[b]*(int(b==c)*P[a,l]-int(b==l)*P[a,c]))
    def nab(T,j,*args):
        return d(j,T(*args))-sum(G(k,j,i)*T(*args[:m],k,*args[m+1:]) for m,i in enumerate(args) for k in I if G(k,j,i)!=0)
    @cache
    def T(a,c,b):
        pp=lambda i,j:P[i,j]
        return simp(nab(pp,c,a,b)-nab(pp,a,c,b))
    @cache
    def divW(a,c,b):
        return simp(sum(nab(W,d0,a,c,b,d0)/g[d0] for d0 in I))
    zero('Coordinate Weyl divergence and Cotton',(T(*u)-divW(*u) for u in idx(3)),simp)
    B=s.Matrix(4,4,lambda a,b:simp(sum(nab(T,c,int(a),c,int(b))/g[c]+P[c,c]*W(int(a),c,int(b),c)/g[c]**2 for c in I)))
    zero('Coordinate trace and divergence',[sum(B[i,i]/g[i] for i in I)]+[sum(nab(lambda a,b:B[a,b],i,i,j)/g[i] for i in I) for j in I],simp)
    zero('Radial weight with arbitrary lapse and scale',(y-simp(y.subs(o,1).doit())/o**2 for y in B),simp)
    def unit(a,b,c,l):
        if {a,b}!={c,l}: 
            if W(a,b,c,l)!=0:raise AssertionError()
            return 0
        return simp(W(a,b,c,l)/(g[a]*g[b]))
    ps=spin(unit,'Radial')
    mass,lam,alpha,h=s.symbols("m Lambda alpha h")
    F=1-2*mass/r-lam*r**2/3
    def ev(y,F,O):return simp(y.subs({f:F,o:O}).doit())
    for name,ff,oo in [('I',F,1),('II',F,1+h*r),('III',F+alpha/r**2,1)]:
        b0,s0=[[ev(M[i,i]/g[i],ff,oo) for i in I] for M in (B,S)]
        w=[ev(y,ff,oo) for y in ps]
        zero(name+" Weyl spinors",[p+mass/(r**3*oo**2)-(alpha/r**4 if name=="III" else 0) for p in w],simp)
        if name=="II":zero("Scale null witness",[s0[0]-s0[1]+4*h**2*ff/oo**4],simp)
        if name=="III":zero("Bach and scale witnesses",[b0[0]-b0[1]+4*alpha*ff/r**6,s0[0]-s0[2]+2*alpha/r**4],simp)
        zero(name+' off diagonal',(ev(M[i,j],ff,oo) for M in (B,S) for i,j in idx(2) if i!=j))
        if name!='III':zero(name+' Bach',b0)
        if name=='I':zero('Einstein constant',s0+[ev(scal,ff,oo)-4*lam])
        if name=='II':catch('Rescaled Einstein fails fixed scale',s0[0]-s0[1])
        if name=='III':
            catch('Lapse deformation triggers Bach',b0[0]-b0[1])
            catch('Wrong Bach weight',ev(B[0,0],ff,1+h*r)-ev(B[0,0],ff,1))
            catch('Wrong Cotton slot',ev(sum(nab(lambda a,c,b:T(c,b,a),i,0,i,0)/g[i]-nab(T,i,0,i,0)/g[i] for i in I),ff,1))

def solution():
    t,k,u,v=s.symbols("t k u v")
    e1,e2,e3=[s.eye(3)[:,i] for i in range(3)]
    O=s.zeros(3,1); phi=s.sqrt(2)*k/t
    A=[O,phi*e1,phi*e2,O]
    D=lambda i,B:B.diff(t) if i==0 else O
    F=lambda i,j:D(i,A[j])-D(j,A[i])+A[i].cross(A[j])
    J=[sum((D(i,F(i,j))+A[i].cross(F(i,j)) for i in I),O) for j in I]
    zero("Exact SU(2) family",(x for j in I for x in J[j]-2*(1-k**2)*A[j]/t**2))
    zero("Noncommuting solution",list(F(0,1).cross(F(0,2)).subs(k,1)-2*e3/t**4))
    for sign in (-1,1):
        zero("Chirality "+str(sign),list((F(0,1)+sign*F(2,3)).subs(k,1)+s.sqrt(2)*e1/t**2))
    n=[1+u*v,s.I*(1-u*v),u-v,s.I*(u+v)]
    zero("Null sky and on shell current",[dot(n,n)]+list(sum((a*b.subs(k,1) for a,b in zip(n,J)),O)))
    catch('Off shell current on sky',sum((a*b.subs(k,2) for a,b in zip(n,J)),O)[0])
if __name__=='__main__':
    sky();transfer();solution();algebra();gravity()
    print(json.dumps(dict(method="SymPy "+s.__version__+", symbolic words, sky residues, coordinate curvature",positive=passed,negative=rejected),indent=2))
