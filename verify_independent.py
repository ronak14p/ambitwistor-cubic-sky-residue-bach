#!/usr/bin/env python3
"""Independent SU(2) rational arithmetic, unshuffles and Cartan equations."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, permutations
from functools import lru_cache
import json
import sympy as sp

checks={}; mutations={}
def verify(title,items):
    count=0
    for x in items:
        if x!=0:raise ArithmeticError((title,x))
        count+=1
    if count==0:raise ArithmeticError(title)
    checks[title]=count
def reject(title,y):
    if y==0:raise ArithmeticError(title)
    mutations[title]=str(y)

# s=t/sqrt(2), y=x1+s. Represent SU(2) in the real adjoint basis.
Z=(0,0,0)
R=range(4)
def vec(*xs):return tuple(map(sum,zip(*xs)))
def mul(a,x):return tuple(a*i for i in x)
def Lie(a,b):
    return tuple(a[i-2]*b[i-1]-b[i-2]*a[i-1] for i in range(3))
def up(x):return (mul(Q(1,2),vec(x[0],x[1])),mul(Q(1,2),vec(x[0],mul(3,x[1]))),x[2],x[3])
def curl(k,a):
    return tuple(tuple(vec(mul(k[i],a[j]),mul(-k[j],a[i])) for j in R) for i in R)
def product2(a,b):
    return tuple(tuple(vec(Lie(a[i],b[j]),Lie(b[i],a[j])) for j in R) for i in R)
def dstar(k,T):
    K=((k[0]+k[1])*Q(1,2),(k[0]+3*k[1])*Q(1,2),k[2],k[3])
    return tuple(vec(*(mul(K[i],T[i][j]) for i in R)) for j in R)
def act(a,T):
    A=up(a)
    return tuple(vec(*(Lie(A[i],T[i][j]) for i in R)) for j in R)
def combine(*X):return tuple(vec(*u) for u in zip(*X))
@lru_cache(None)
def vertex(items):
    deg=sum(a for a,b,c in items)+1
    k=vec(*(b for a,b,c in items))
    if not -1<=deg<=2:return None
    (a,ka,x),*rest=items
    if len(items)==1:
        if a==-1:y=tuple(mul(i,x) for i in k)
        elif a==0:y=dstar(k,curl(k,x))
        else:y=vec(*(mul(i,j) for i,j in zip(k,up(x))))
    elif len(items)==2:
        (b,kb,w),=rest
        if b<a:
            v=vertex(tuple(reversed(items)))
            if not v:return None
            y=v[2]
            if a*b%2:y=mul(-1,y) if deg in (-1,2) else tuple(mul(-1,j) for j in y)
        elif a==-1:
            y=Lie(w,x) if b in (-1,2) else tuple(Lie(j,x) for j in w)
        elif a==b==0:y=combine(dstar(k,product2(x,w)),act(x,curl(kb,w)),act(w,curl(ka,x)))
        elif (a,b)==(0,1):y=vec(*(Lie(i,j) for i,j in zip(up(x),w)))
        else:return None
    elif len(items)==3 and all(d==0 for d,k,x in items):
        y=combine(*(act(items[i][2],product2(items[i-1][2],items[i-2][2])) for i in range(3)))
    else:return None
    return deg,k,y
def unshuffle(B,bad=False):
    L=len(B)
    total=[0]*(3 if sum(a for a,b,c in B)+2 in (-1,2) else 12)
    for m in range(1,min(3,L)+1):
        for S in combinations(range(L),m):
            sign=(-1)**(sum(B[i][0]*B[j][0] for i in S for j in range(i) if j not in S)%2)
            inner=vertex(tuple(B[i] for i in S))
            if not inner:continue
            outer=vertex((inner,)+tuple(v for i,v in enumerate(B) if i not in S))
            if not outer:continue
            if bad and 3 in (m,L-m+1):sign=-sign
            res=outer[2] if len(total)==3 else sum(outer[2],())
            total=[v+sign*w for v,w in zip(total,res)]
    return total
def gauge():
    def data(j,d):
        def c(h):return tuple(Q((j+2)**(i+1)+(h+3)**(3-i)+i*h*j,1+i) for i in range(3))
        return d,(1-j,2*j+1,j*j-3,2-j),c(0) if d in (-1,2) else tuple(c(i) for i in R)
    # Direct contraction on oblique components, with genuinely independent
    # two-form and equation data. Inclusion and projection act degreewise.
    _,k,a=data(1,0)
    _,_,e=data(2,1)
    b=product2(a,e)
    H=curl(k,e)
    def linear_field(a,b):
        return dstar(k,b),tuple(combine(x,tuple(mul(-1,v) for v in y)) for x,y in zip(curl(k,a),b))
    def homotopy(H):return tuple(tuple(mul(-1,v) for v in x) for x in H)
    def project(e,H):return combine(e,dstar(k,H))
    def compare(v,w):return [i-j for x,y in zip(v,w) for i,j in zip(x,y)]
    E,Y=linear_field(a,b)
    db=homotopy(Y)
    p=project(e,H)
    X,U=linear_field((Z,)*4,homotopy(H))
    verify('Oblique contraction on fields and equations',
           compare(project(E,Y),dstar(k,curl(k,a)))+compare(combine(X,p),e)
           +sum((compare(combine(j,l),r) for j,l,r in zip(db,curl(k,a),b)),[])
           +sum((compare(x,y) for x,y in zip(U,H)),[]))
    for n in range(1,6):
        profiles=combinations_with_replacement(range(-1,3),n)
        verify('Rational unshuffles '+str(n),(v for p in profiles if -3<=sum(p)<=0
               for v in unshuffle(tuple(data(j,d) for j,d in enumerate(p)))))
    reject('Flipped ternary coupling',next(x for x in unshuffle(tuple(data(i,j) for i,j in enumerate((-1,0,0))),True) if x))
    # Laurent coefficient of a=s^{-1}a0. Curvature s^{-2}, equation s^{-3}.
    for k in (1,2):
        a=((-k,0,0),(k,0,0),(0,k,0),Z)
        d=curl((-1,0,0,0),a)
        b=product2(a,a)
        F=tuple(tuple(vec(d[i][j],mul(Q(1,2),b[i][j])) for j in R) for i in R)
        J=combine(dstar((-2,0,0,0),F),act(a,F))
        tree=combine(dstar((-2,0,0,0),d),act(a,d),
                     tuple(mul(Q(1,2),v) for v in combine(dstar((-2,0,0,0),b),act(a,b))))
        verify('Laurent transfer '+str(k),(x-y for i,j in zip(J,tree) for x,y in zip(i,j)))
        verify('Oblique current '+str(k),(x-(1-k*k)*y for i,j in zip(J,a) for x,y in zip(i,j)))
        if k==2: reject('Off shell Laurent coefficient',J[1][0])
        else:reject('Curvature forced Abelian',Lie(F[0][1],F[1][2])[1])
    vertex.cache_clear()

def cartan():
    r,m,L,q,h=sp.symbols('r m L q h',positive=True)
    def norm(y):return sp.factor(sp.cancel(y))
    f=1-2*m/r-L*r**2/3+q/r**2
    O=1+h*r
    # Cartan equations of the doubly warped product with round unit sphere.
    # Store k_i/sqrt(f) and T_i1i/sqrt(f) to eliminate frame radicals.
    der=lambda a:sp.diff(a,r)/O
    rootder=lambda a:f*der(a)+der(f)*a/2
    u=der(O)/O+der(f)/(2*f)
    v=der(O*r)/(O*r)
    rate=[u,0,v,v]
    tang=(0,2,3)
    K={(1,i):norm(-rootder(rate[i])-f*rate[i]**2) for i in tang}
    K[0,2]=K[0,3]=norm(-f*u*v)
    K[2,3]=norm(1/(O*r)**2-f*v*v)
    def sec(i,j):return K.get((i,j),K.get((j,i),0))
    ric=[norm(sum(sec(i,j) for j in R)) for i in R]
    tr=norm(sum(ric))
    P=[norm((x-tr/6)/2) for x in ric]
    E=[norm(x-tr/4) for x in ric]
    def w(i,j):return norm(sec(i,j)-P[i]-P[j]) if i!=j else 0
    X=2*(m*r-q)/(r**4*O**2)
    verify('Both chiral curvature blocks',(norm(w(i,j)-(X if (i,j) in ((0,1),(2,3)) else -X/2)) for i,j in combinations(R,2)))
    T={i:norm(der(P[i])-rate[i]*(P[1]-P[i])) for i in tang}
    B=[]
    for i in R:
        div=f*sum(rate[j]*T[j] for j in tang) if i==1 else rootder(T[i])+f*(sum(rate)-rate[i])*T[i]
        B.append(norm(div+sum(P[j]*w(i,j) for j in R)))
    verify('Cartan trace and conservation',[norm(sum(B)),norm(der(B[1])+sum(rate[i]*(B[1]-B[i]) for i in tang))])
    verify('Weight for mixed components',(norm(x*O**4-x.subs(h,0)) for x in B))
    verify('Vacuum and rescaled vacuum',[norm(x.subs(q,0)) for x in B]+[norm(x.subs({q:0,h:0})-L) for x in ric])
    verify('Cartan null projections',[norm(B[0]-B[1]+4*q*f/r**6/O**4),
           norm(E[0]-E[1]+4*h**2*f/O**4),norm((E[0]-E[2]).subs(h,0)+2*q/r**4)])
    reject('Mixed weight minus two',norm(B[0]*O**2-B[0].subs(h,0)))
    reject('Bach flat implies fixed Einstein',norm((E[0]-E[1]).subs(q,0)))
    reject('Charge preserves Bach flatness',norm((B[0]-B[1]).subs(h,0)))
    reject('Drop Schouten coupling',norm(sum(P[j]*w(0,j) for j in R).subs(q,0)))
if __name__=='__main__':
    gauge();cartan()
    print(json.dumps(dict(method="Rational adjoint unshuffles and Cartan sectional curvatures",positive=checks,negative=mutations),indent=2))
