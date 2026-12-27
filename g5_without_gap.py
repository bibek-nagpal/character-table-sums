# GAP-free check: Burnside-Dixon character table (mod prime) of the explicit group of order 1500
import itertools,random
p=5; q=next(n for n in range(6001,10**5,60) if all(n%d for d in range(2,int(n**.5)+1)))
mm=lambda A,B:tuple((A[2*i]*B[j]+A[2*i+1]*B[2+j])%p for i in range(2) for j in range(2))
I=(1,0,0,1); a=(0,p-1,1,1); inv=lambda A:(A[3],-A[1]%p,-A[2]%p,A[0])
SLs=[M for M in itertools.product(range(p),repeat=4) if (M[0]*M[3]-M[1]*M[2])%p==1]
b=next(M for M in SLs if mm(M,M)==(p-1,0,0,p-1) and mm(mm(M,a),inv(M))==inv(a))
K={I};fr=[I]
while fr:
    x=fr.pop()
    for g in(a,b):
        y=mm(x,g)
        if y not in K:K.add(y);fr.append(y)
h=3 # 1/2 mod 5
act=lambda M,v:((M[0]*v[0]+M[1]*v[1])%p,(M[2]*v[0]+M[3]*v[1])%p); om=lambda v,w:(v[0]*w[1]-v[1]*w[0])%p
def mul(x,y): # (v,c,M)(w,d,N)=(v+Mw, c+d+om(v,Mw)/2, MN)
    w=act(x[2],y[0]); return (((x[0][0]+w[0])%p,(x[0][1]+w[1])%p),(x[1]+y[1]+h*om(x[0],w))%p,mm(x[2],y[2]))
G=[((i,j),c,M) for i in range(p) for j in range(p) for c in range(p) for M in K]; e=((0,0),0,I)
for _ in range(3000):
    x,y,z=random.sample(G,3); assert mul(mul(x,y),z)==mul(x,mul(y,z))
def ginv(x):
    y=x
    while mul(y,x)!=e: y=mul(y,x)
    return y
iv={x:(e if x==e else ginv(x)) for x in G}
cls={};C=[]
gens=[((1,0),0,I),((0,1),0,I),((0,0),0,a),((0,0),0,b)]
for x in [e]+G:
    if x in cls: continue
    orb=[x];cls[x]=len(C)
    for y in orb:
        for g in gens:
            z=mul(mul(g,y),iv[g])
            if z not in cls: cls[z]=len(C);orb.append(z)
    C.append(orb)
k=len(C);n=len(G)
# class matrices M_r[s][t]=#{(x,y) in C_r x C_s: xy=z_t}; random combination
co=[random.randrange(q) for _ in range(k)]
A=[[0]*k for _ in range(k)]
for t in range(k):
    z=C[t][0]
    for x in G: s=cls[mul(iv[x],z)]; A[s][t]=(A[s][t]+co[cls[x]])%q
def null(M):
    M=[r[:] for r in M];piv=[];r=0
    for c in range(k):
        i=next((i for i in range(r,k) if M[i][c]%q),None)
        if i is None: continue
        M[r],M[i]=M[i],M[r];v=pow(M[r][c],-1,q);M[r]=[x*v%q for x in M[r]]
        for i in range(k):
            if i!=r and M[i][c]: f=M[i][c];M[i]=[(x-f*y)%q for x,y in zip(M[i],M[r])]
        piv.append(c);r+=1
    return [ [ (1 if j==f else (-M[piv.index(j)][f])%q if j in piv else 0) for j in range(k)] for f in range(k) if f not in piv]
# eigenvalues through Krylov minimal polynomial (Berlekamp-free: linear algebra), roots by evaluation
v=[random.randrange(q) for _ in range(k)];kr=[v]
for _ in range(k): kr.append([sum(A[i][j]*kr[-1][j] for j in range(k))%q for i in range(k)])
aug=[[kr[j][i] for j in range(k)]+[kr[k][i]] for i in range(k)]
for c in range(k):
    i=next(i for i in range(c,k) if aug[i][c]);aug[c],aug[i]=aug[i],aug[c];w=pow(aug[c][c],-1,q);aug[c]=[x*w%q for x in aug[c]]
    for i in range(k):
        if i!=c and aug[i][c]: f=aug[i][c];aug[i]=[(x-f*y)%q for x,y in zip(aug[i],aug[c])]
pol=[-aug[i][k]%q for i in range(k)]+[1]
def ev(x):
    r=0
    for c in reversed(pol): r=(r*x+c)%q
    return r
roots=[x for x in range(q) if ev(x)==0];assert len(roots)==k
deg=[];S=0;T=0
for r in roots:
    At=[[(A[i][j]-(r if i==j else 0))%q for j in range(k)] for i in range(k)]
    N=null(At);assert len(N)==1;w=N[0];s=pow(w[0],-1,q);w=[x*s%q for x in w]  # w[s]=|C_s|chi(s)/chi(1)
    ci=[cls[iv[c[0]]] for c in C]
    t=sum(w[i]*w[ci[i]]*pow(len(C[i]),-1,q) for i in range(k))%q; d2=n*pow(t,-1,q)%q
    d=next(d for d in range(1,40) if d*d%q==d2);deg.append(d);S+=sum(w[i]*d*pow(len(C[i]),-1,q) for i in range(k))
S%=q
print('group order',n,'classes',k,'prime',q,'degree sum',sum(deg),'sum of squares',sum(d*d for d in deg),'table sum',S if S<q/2 else S-q, 'K gens',a,b,'degrees',sorted(deg))
