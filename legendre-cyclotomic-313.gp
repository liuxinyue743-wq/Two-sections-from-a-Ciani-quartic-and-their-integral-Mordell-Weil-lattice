default(parisizemax,128000000);
local_run(n)={
 my(E=ellinit([0,6,0,-72,0]),p=5,d=313,M,s,V,W,Q,b,h,alpha,alphaval,e,a,j,te,sums,res,init=getabstime());
 check(ellglobalred(E)[1]==576 && ellap(E,5)==2,"low-level input");
 [M,s]=msfromell(E,1); h=p^n; b=d*h;
 print("symbols ready: level=",ellglobalred(E)[1]," elapsed ms=",getabstime()-init," conductor=",b);
 V=vector(h);W=vector(h);
 for(a=1,b-1,
  if(a%p==0||a%d==0,next); j=a%h;te=kronecker(d,a);
  V[j]+=te*mseval(M,s,[oo,a/b]);
  W[j]+=te*mseval(M,s,[oo,a/(b/p)]);
 );
 check(denominator(V)%p!=0 && denominator(W)%p!=0,"integral masses");
 alpha=padicappr(x^2-2*x+5,2+O(5^(n+2)))[1];
 alphaval=lift(alpha+O(5^(n-1)));
 Q=vector(h,j,Mod(alphaval^(-n)*V[j]-alphaval^(-n-1)*W[j],5^(n-1)));
 e=vector(h,j,if(j%p, lift((log(lift(Mod(j/d,h))+O(p^(n+2)))/log(6+O(p^(n+2))))+O(p^(n-1))),0));
 sums=vector(4,r,sum(j=1,h,Q[j]*binomial(e[j],r-1)));
 print("mass denominator checks ",[denominator(V),denominator(W)]);
 print("unit root, moments d0..3=", [alphaval,sums],"; milliseconds=",getabstime()-init);
 res=vector(4,j,lift(sums[j])); res;
};
check(ok,s)=if(!ok,error(s));
\\ Verify E_* invariants, Section 4.1 ell2cover cross-check, and p=5 full Galois image.
{
  my(E=ellinit([0,1878,0,-7053768,0]),Em=ellminimalmodel(E));
  check(Em[1..5]==[0,0,0,-8229396,4906287520],"minimal model");
  check(E.j==21952/9 && ellglobalred(E)[1]==56430144,"j and conductor");
  check(vector(3,k,elllocalred(E,[2,3,313][k])[4])==[4,4,4],"Tamagawa numbers");
  check(#ell2cover(Em)==4,"ell2cover 2-Selmer dimension");
  check(ellap(E,5)==-2 && kronecker(313,5)==-1,"ordinary at p=5");
  check(ellap(E,7)==-4 && polisirreducible(Mod(x^2+4*x+2,5)),"irreducible mod 5");
  check(ellap(E,41)==2 && ellcard(ellinit(E,41))==40,"nonscalar transvection mod 5");
  print("E_STAR_INVARIANTS_ELL2COVER_AND_MOD5_GALOIS_PASS");
}
r2=local_run(2); check(r2==[0,0,1,1],"n=2 mod 5 mismatch"); print("CYCLO_313_N2=",r2);
r3=local_run(3); check(r3==[0,0,1,1],"n=3 mod 25 mismatch"); print("CYCLO_313_N3=",r3);
r4=local_run(4); check(r4==[0,0,26,1],"n=4 mod 125 mismatch"); print("CYCLO_313_N4=",r4);
quit()
