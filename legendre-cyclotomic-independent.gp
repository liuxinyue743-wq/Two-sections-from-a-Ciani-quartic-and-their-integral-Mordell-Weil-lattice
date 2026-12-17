\\ Independent finite twisted modular-symbol implementation using direct j,b.
check(ok,s)=if(!ok,error(s));
E=ellinit([0,6,0,-72,0]);[M,s]=msfromell(E,1);
{for(n=2,4,
  my(p=5,D=313,m=5^n,mm=m/5,modulus=5^(n-1),u=lift(padicappr(x^2-2*x+5,2+O(5^7))[1]+O(5^(n-1))),R=vector(4));
  for(j=1,m-1,
    if(j%5==0,next);
    my(t=lift(log(j+O(5^8))/log(6+O(5^8))+O(5^(n-1))),A=0,B=0);
    for(b=1,D-1,
      my(h=kronecker(D,b));
      A+=h*mseval(M,s,[oo,j/m+b/D]);
      B+=h*mseval(M,s,[oo,(j%mm)/mm+b/D]);
    );
    my(a=-u,mu=Mod(a^(-n)*A-a^(-n-1)*B,modulus));
    for(k=1,4,R[k]+=mu*binomial(t,k-1));
  );
  print([n,lift(R)]);
  check(lift(R)==if(n==2,[0,0,1,1],if(n==3,[0,0,1,1],[0,0,26,1])),"three-level twisted sum");
);}
print("INDEPENDENT_CYCLOTOMIC_313_PASS");
quit()
