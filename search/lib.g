SetInfoLevel(InfoWarning,0);
# returns [status, b, s or lower bound]. status 0: s>=b certified by bound with class data; 1: full table computed
test:=function(G) local cd,b,D,cl,Z,Gd,lb,c,n,l,irr,s,ab,k,q;
 n:=Size(G); if IsAbelian(G) then return [2,n,n]; fi;
 cd:=CharacterDegrees(G); b:=Sum(cd,x->x[1]*x[2]); Z:=Centre(G); q:=n/Size(Z);
 D:=Maximum(List(Filtered(cd,x->x[1]^2<q and q mod x[1]=0),x->x[1])); Gd:=DerivedSubgroup(G); ab:=n/Size(Gd);
 cl:=ConjugacyClasses(G); lb:=0;
 for c in cl do if Size(c)=1 then lb:=lb+1; else l:=1; if Size(c)<=1 then l:=1; fi; lb:=lb+l+QuoInt(Size(c)-l+D-1,D); fi; od;
 if lb>b then return [0,b,lb]; fi;
 irr:=Irr(CharacterTable(G)); s:=Sum(irr,x->Sum(ValuesOfClassFunction(x),y->y)); return [1,b,s]; end;;
