from fractions import Fraction as F
from sympy import factorint, primerange
import sys
def dic(m): b=2*m+2; return b+2*(m//2),b,4*m
def cyc(n): return n,n,n
SP={'2T':(3*1+0,12,24)}
def G(p,K):
    s,b,o=K; B=(p*p-p+1)*b+p*p-1
    return F(B+(p-1)*(p*p-1-(p-1)*b)+(p*p-1)//o*(b-1)+p*(s-b),B)
def dih(n):
    b=n+1 if n%2 else n//2*1+3 if 0 else (n+1 if n%2 else 4+2*(n//2-1))
    if n%2: s=b+(n-1)//2
    else: s=b+sum((4 if k%2==0 else 0)-1-(-1)**k for k in range(1,n//2+1))
    return F(s,b)
def run(PM,B):
    R={}
    def add(k,r):
        if r!=1 and r not in R:
            f={}
            for q,e in factorint(r.numerator).items(): f[q]=e
            for q,e in factorint(r.denominator).items(): f[q]=f.get(q,0)-e
            if max(f)<=B: R[r]=(k,f)
    for n in range(3,2*B): add(('Dih',n),dih(n))
    for m in range(2,B): x=dic(m); add(('Dic',m),F(x[0],x[1]))
    for p in primerange(3,PM):
        for sgn in(1,-1):
            N=p+sgn
            for d in range(2,N+1):
                if N%d==0:
                    add(('H',p,'C',d),G(p,cyc(d)))
                    if d%2==0 and d>=4: add(('H',p,'Dic',d//2),G(p,dic(d//2)))
    for l in open('cs/rat.txt'):
        w=l.split()
        if len(w)==5 and w[0]=='R': add(('SG',int(w[1]),int(w[2])),F(int(w[3]),int(w[4])))
    KK={}
    for l in open('ks.txt'):
        w=l.split(); KK[int(w[1])]=(int(w[2]),int(w[3]),int(w[1]))
    for p in primerange(5,PM):
        for o,K in KK.items():
            ok={24:True,48:p%8 in(1,7),120:p%10 in(1,9)}[o] and o%p
            if ok: add(('H',p,'BP',o),G(p,K))
    for q in range(3,3*B):
        f=factorint(q)
        if len(f)==1:
            for d in range(2,q):
                if (q-1)%d==0: b=d+q-1; add(('Frob',q,d),F(b+(q-1)//d*(d-1),b))
    items=list(R.items()); ps=sorted({q for _,(k,f) in items for q in f}); print(len(items),len(ps),'neg:',[(k,str(r)) for r,(k,f) in items if r<1][:20])
    import numpy as np
    from scipy.optimize import milp,LinearConstraint,Bounds
    from scipy.sparse import lil_matrix
    A=lil_matrix((len(ps)+1,len(items))); ix={q:i for i,q in enumerate(ps)}
    for j,(r,(k,f)) in enumerate(items):
        for q,e in f.items(): A[ix[q],j]=e
        if r<1: A[len(ps),j]=1
    lo=np.zeros(len(ps)+1); hi=np.zeros(len(ps)+1); lo[-1]=1; hi[-1]=np.inf
    for integ in (0,1):
        res=milp(np.ones(len(items)),constraints=LinearConstraint(A.tocsr(),lo,hi),integrality=np.full(len(items),integ),bounds=Bounds(0,np.inf),options={'time_limit':100})
        print(integ,res.status,res.message, res.fun)
        if res.x is None: return
    sol=[(int(round(x)),items[j][1][0],items[j][0]) for j,x in enumerate(res.x) if x>.5]
    pr=F(1)
    for m,k,r in sol: pr*=r**m; print(m,k,r)
    print('product',pr)
run(int(sys.argv[1]),int(sys.argv[2]))
