\\ Exact cyclotomic certificate for the lambda=-2 example at p=7.
check(ok,msg)=if(!ok,error(msg));
p=7; D=313; m=p^2;
A=ellinit([0,6,0,-72,0]); E=ellinit([0,1878,0,-7053768,0]);
check(ellglobalred(A)[1]==576 && ellglobalred(E)[1]==56430144,"conductors");
check(ellap(A,p)==4 && ellap(E,p)==-4 && kronecker(D,p)==-1,"ordinary and twist sign");
cp=vector(3,k,elllocalred(E,[2,3,313][k])[4]);
check(cp==[4,4,4],"finite Tamagawa factors");
check(polisirreducible(Mod(x^2+2*x+5,p)) && ellap(E,5)==-2,"irreducible residual representation");
check(ellap(E,29)==2 && ellcard(ellinit(E,29))==28,"nonidentity transvection");
print("ordinary and residual inputs ",[ellap(A,p),ellap(E,p),cp,ellap(E,5),ellap(E,29),ellcard(ellinit(E,29))]);

[M,s]=msfromell(A,1);
exponent_table=vector(p,k,Mod((1+p)^((p-1)*(k-1)),m));
teich_exp_index(j)={my(u=Mod(j,m)^(p-1));for(k=1,p,if(u==exponent_table[k],return(k)));error("exponent");};
alphaA=Mod(ellap(A,p),p); alphaE=kronecker(D,p)*alphaA;

\\ First use the target index j and sum over the twist variable b.
V=vector(p); W=vector(p);
{for(j=1,m-1,
  if(j%p==0,next);
  k=teich_exp_index(j);
  for(b=1,D-1,
    h=kronecker(D,b);
    V[k]+=h*mseval(M,s,[oo,j/m+b/D]);
    W[k]+=h*mseval(M,s,[oo,(j%p)/p+b/D]);
  );
);}
check(denominator(V)%p && denominator(W)%p,"direct mass denominators");
C=vector(p,k,alphaE^(-2)*V[k]-alphaE^(-3)*W[k]);

\\ Second group by original numerator a modulo 7^2.
V2=vector(p); W2=vector(p);
{for(a=1,D*m-1,
  if(a%p==0 || a%D==0,next);
  k=teich_exp_index(lift(Mod(a/D,m)));
  h=kronecker(D,a);
  V2[k]+=h*mseval(M,s,[oo,a/(D*m)]);
  W2[k]+=h*mseval(M,s,[oo,a/(D*p)]);
);}
check(V2==V && W2==-W,"exact correspondence of both twist sums");
check(denominator(V2)%p && denominator(W2)%p,"grouped mass denominators");
C2=vector(p,k,alphaA^(-2)*V2[k]-alphaA^(-3)*W2[k]);
check(C==C2,"stabilized moments agree");
R=vector(4,j,sum(k=1,p,C[k]*binomial(k-1,j-1)));
check(lift(C)==[0,6,6,0,5,6,5] && lift(R)==[0,0,3,5],"exact mod seven output");
print("mass by exponent ",lift(C));
print("moments c0..c3 ",lift(R));
print("LEGENDRE_SHA7_CYCLOTOMIC_CERTIFICATE_PASS");
quit()

