# Searches for direct products of order below 5536440000 with s = b, built from
#  (i) the non-abelian groups listed in cs/rat.txt (orders at most 214, some orders missing), and
#  (ii) the groups P:K of the paper with K any subgroup of SL(2,p) of order prime to p (cyclic, dicyclic, SL(2,3), binary octahedral, SL(2,5)).
from fractions import Fraction as F
from sympy import primerange
import sys
N=5536440000
def G(p,s,b,o):
    B=(p*p-p+1)*b+p*p-1
    return F(B+(p-1)*(p*p-1-(p-1)*b)+(p*p-1)//o*(b-1)+p*(s-b),B)
R={}   # ratio -> (least order, name)
def add(r,o,n):
    if o<=N and (r not in R or R[r][0]>o): R[r]=(o,n)
for l in open('cs/rat.txt'):
    w=l.split()
    if len(w)==5 and w[0]=='R': add(F(int(w[3]),int(w[4])),int(w[1]),('SmallGroup',int(w[1]),int(w[2])))
for p in primerange(3,1800):
    for e in(1,-1):
        for d in range(1,p+e+1):
            if (p+e)%d: continue
            add(G(p,d,d,d),p**3*d,('P:C',p,d))
            if d%2==0 and d>=4:
                m=d//2; b=2*m+2; add(G(p,b+2*(m//2),b,4*m),p**3*4*m,('P:Dic',p,4*m))
    if p>=5: add(G(p,14,12,24),p**3*24,('P:SL(2,3)',p))
    if p>=5 and p%8 in(1,7): add(G(p,24,18,48),p**3*48,('P:2O',p))
    if p>5 and p%10 in(1,9): add(G(p,38,30,120),p**3*120,('P:SL(2,5)',p))
neg=sorted((o,r,n) for r,(o,n) in R.items() if r<1); pos=sorted((r,o,n) for r,(o,n) in R.items() if r>1)
print('ratios',len(R),'below 1:',len(neg),'equal 1:',[R[r] for r in R if r==1])
mino=min(o for r,o,n in pos); posmap={r:(o,n) for r,o,n in pos}; best=[N+1]; found=[]; nodes=0
def fill(t,budget,i,used,order):
    # write t>1 as a product of ratios from pos, in non-decreasing order starting at index i
    global nodes; nodes+=1
    h=posmap.get(t)
    if h and h[0]<=budget and t>=pos[i][0]:
        found.append((order*h[0],used+[h[1]]))
    for j in range(i,len(pos)):
        r,o,n=pos[j]
        if r*r>t: break
        if o*mino<=budget: fill(t/r,budget//o,j,used+[n],order*o)
def negs(i,t,order,used):
    for j in range(i,len(neg)):
        o,r,n=neg[j]
        if order*o*mino>N: break
        fill(t/r,N//(order*o),0,used+[n],order*o); negs(j,t/r,order*o,used+[n])
negs(0,F(1),1,[]); found.sort(key=lambda x:x[0]); print('nodes',nodes); print(len(found),'products with s=b and order at most',N)
for f in found[:5]: print(f)
