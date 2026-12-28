# The search that led to G_5: extensions P:K for p = 5, with K a subgroup of SL(2,5), up to conjugacy, of order prime to 5.
# For each K it prints the order, s and b computed from the character table, and s-b from the formula in Proposition 3.3.
SetInfoLevel(InfoWarning,0);
sums:=function(G) local irr; irr:=Irr(CharacterTable(G));
  return [Sum(irr,x->Sum(ValuesOfClassFunction(x),y->y)),Sum(irr,x->x[1])]; end;;
# extraspecial group of order p^3, exponent p, extended by K <= SL(2,p), as 4x4 matrices over GF(p)
ext:=function(p,gensK) local F,o,J,emb,gens;
  F:=GF(p); o:=One(F); J:=[[0,1],[-1,0]]*o;
  emb:=function(M,v) local w,A,i,j; w:=(v*TransposedMat(J))*M; A:=NullMat(4,4,F);
    A[1][1]:=o; A[4][4]:=o;
    for i in [1,2] do for j in [1,2] do A[i+1][j+1]:=M[i][j]; od; A[i+1][4]:=v[i]; A[1][i+1]:=w[i]; od;
    return A; end;
  gens:=List(gensK,M->emb(M,[0,0]*o));
  Add(gens,emb(IdentityMat(2,F),[1,0]*o)); Add(gens,emb(IdentityMat(2,F),[0,1]*o));
  return Image(IsomorphismPcGroup(Group(gens))); end;;
for K in List(ConjugacyClassesSubgroups(SL(2,5)),Representative) do
  if Size(K) mod 5<>0 and Size(K)>1 then
    G:=ext(5,GeneratorsOfGroup(K)); v:=sums(G); k:=sums(K);
    f:=4*(24-4*k[2])+24/Size(K)*(k[2]-1)+5*(k[1]-k[2]);
    Print("K = ",StructureDescription(K),": order ",Size(G),", s = ",v[1],", b = ",v[2],", formula s-b = ",f);
    if f=v[1]-v[2] then Print("  OK\n"); else Print("  MISMATCH\n"); fi;
  fi; od;
