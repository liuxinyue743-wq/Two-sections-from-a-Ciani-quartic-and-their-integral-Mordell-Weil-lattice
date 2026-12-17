\\ Independent coordinate audit of manuscript Theorem 1 (no original certificate loaded).
\\ Base field Q(i)(w): rationalize a^2-b^2=1 by a=(w+w^-1)/2, b=(w-w^-1)/2.
\\ x is the common Legendre input abscissa, y the output-abscissa indeterminate.
UnitAt(expression,F,label)={
  if(poldegree(gcd(numerator(expression),F))>0,error("nonunit: ",label));
  if(poldegree(gcd(denominator(expression),F))>0,error("pole: ",label));
};
InAlgebra(expression,F)={
  Mod(numerator(expression),F)/Mod(denominator(expression),F);
};
Coeffs(expression)={vector(4,k,polcoeff(lift(expression),k-1,x))~};

CrossCheck(j)={
  my(im=Mod(z,z^2+1), a=(w+1/w)/2,b=(w-1/w)/2,t0=a^2);
  my(d=t0*(t0-1), p=t0^6-4*t0^5+6*t0^4-2*t0^3+t0^2-2*t0+1, f=4*p/d);
  my(hh=t0*(t0-1)^2, bb=t0^3+t0-1, cc=t0^3-t0+1);
  my(n1=t0^3-2*t0^2+t0+1,n2=bb,n3=t0^3-4*t0^2+3*t0-1);
  my(r=[im*(1+a),1+im*b,a+b], cq=[2*(1+t0),2*(t0-2),-2*(2*t0-1)], e=[(1-t0)^2,t0^2,1]);
  my(jac=vector(3,k,4*r[k]^3+2*cq[k]*r[k]), shift=vector(3,k,2*r[k]^2+cq[k]/3), trans=(1+t0)/3);
  my(k0=5-j);
  for(k=1,3,
    if(r[k]^4+cq[k]*r[k]^2+e[k]!=0 || jac[k]==0,error("bad origin ",k));
    my(delta=4*(x-trans)-shift[k]);
    my(expanded=(delta^3+(6*r[k]^2+cq[k])*delta^2+4*r[k]*jac[k]*delta+jac[k]^2)/64);
    if(expanded!=x*(x-1)*(x-t0),error("quartic transform ",k));
  );

  my(den1=4*(x-trans)-shift[1], denj=4*(x-trans)-shift[j]);
  my(v=r[1]+jac[1]/den1, zj=r[j]+jac[j]/denj);
  my(u=if(j==2,zj,(a/b)*v*zj));
  my(curve=t0*u^4-(t0-1)*v^4+n1*u^2*v^2+(t0-1)*n2*u^2+t0*n3*v^2+t0^3*(t0-1)^3);
  my(cuspole=[2*t0*u^2+n1*v^2+(t0-1)*n2,-2*(t0-1)*v^2+n1*u^2+t0*n3,\
             (2*t0^3*(t0-1)^3+(t0-1)*n2*u^2+t0*n3*v^2)/(t0*v^2)]);
  my(zz=[v,u,(b/a)*u/v], rems=[4*t0*curve,-4*(t0-1)*curve,4*t0*(t0-1)^3*curve/v^4]);
  for(k=1,3,
    if(cuspole[k]^2-p*(zz[k]^4+cq[k]*zz[k]^2+e[k])!=rems[k],error("quartic discriminant ",k));
  );
  \\ On common x the y condition is W_1 d_1^2/J_1 = W_j d_j^2/J_j.
  my(ydiff=cuspole[1]*den1^2/jac[1]-cuspole[j]*denj^2/jac[j]);
  print("common-abscissa gcd, pair 1",j);
  my(g=gcd(numerator(curve),numerator(ydiff))); g/=pollead(g);
  if(poldegree(g)!=4 || poldegree(gcd(g,g'))>0,error("coincidences not four distinct"));
  if(InAlgebra(curve,g)!=0 || InAlgebra(ydiff,g)!=0,error("bad common-abscissa quotient"));
  UnitAt(den1,g,"first input denominator");
  UnitAt(denj,g,"second input denominator");
  UnitAt(v,g,"first chart coordinate");
  my(zk=if(k0==2,u,b*u/(a*v)));
  UnitAt(zk-r[k0],g,"output origin");
  my(rx=InAlgebra(f*(trans+(jac[k0]/(zk-r[k0])+shift[k0])/4),g));
  my(ry=InAlgebra(f*jac[k0]*cuspole[k0]/(4*a*b*(zk-r[k0])^2),g));
  if(ry^2!=rx*(rx-f)*(rx-t0*f),error("not on output curve"));

  \\ Interpolate ordinates as g_y(X) on the four abscissae. Compute M(X) and the
  \\ extra root of the norm of a quadratic plus (linear)*Y, with no candidate point used.
  my(basis=matconcat(vector(4,k,Coeffs(rx^(k-1)))));
  if(matdet(basis)==0,error("output abscissae do not separate"));
  my(relation=basis^-1*Coeffs(rx^4), gycoords=basis^-1*Coeffs(ry));
  my(mx=y^4-sum(k=1,4,relation[k]*y^(k-1)), gy=sum(k=1,4,gycoords[k]*y^(k-1)));
  if(poldegree(gcd(mx,mx'))>0,error("repeated output abscissa"));
  my(g1=lift(Mod(y*gy,mx)), b0=polcoeff(g1,3,y), b1=-polcoeff(gy,3,y));
  if(b1==0,error("fifth root not at finite place"));
  my(beta=b0+b1*y, alpha=-lift(Mod(beta*gy,mx)));
  if(poldegree(alpha)>2,error("bad pole order"));
  my(norm=alpha^2-beta^2*y*(y-f)*(y-t0*f), extra=norm/mx);
  if(denominator(extra)!=1 || poldegree(extra)!=1,error("unexpected norm factorization"));
  my(x5=-polcoeff(extra,0,y)/polcoeff(extra,1,y));
  if(subst(mx,y,x5)==0 || subst(beta,y,x5)==0,error("fifth point not separated"));
  my(y5=-subst(alpha,y,x5)/subst(beta,y,x5));
  if(y5^2!=x5*(x5-f)*(x5-t0*f),error("fifth point is not elliptic"));

  my(sx,sy);
  if(j==2,sx=p^2/d^2; sy=p^2*(hh^2-1)/d^3,
          sx=p*bb^2/(t0^4*(t0-1)^2); sy=p^2*bb*cc/(t0^6*(t0-1)^3));
  if(x5!=sx || y5!=-sy || sy==0,error("wrong signed output ",j));
  print("SIGN_NORM_COMPLEMENT_PASS pair 1",j," deg coinc=4, norm complement 1, (x5,y5)=(x(S),-y(S))");
};
SpecializationCheck()={
  my(E=ellinit([0,0,0,-1156,0]),P1=[289/4,4335/8],P2=[153/4,867/8], ratios=[]);
  if(!ellisoncurve(E,P1) || !ellisoncurve(E,P2),error("member at t=-1"));
  forprime(l=13,61,
    if(!setsearch(Set([13,19,61]),l),next);
    my(count=1+sum(a=0,l-1,1+kronecker(a^3-1156*a,l)));
    if(l==61, if(count!=72,error("61 control")); next);
    if(count!=20,error("torsion control"));
    my(e=ellinit([0,0,0,Mod(-1156,l),0]),R=ellmul(e,P1,4),S=ellmul(e,P2,4),ratio=-1);
    if(R==[0] || ellmul(e,R,5)!=[0],error("order five detection"));
    for(i=0,4,if(ellmul(e,R,i)==S,ratio=i));
    if(ratio<0,error("images not on same cyclic line"));
    ratios=concat(ratios,ratio);
    print("SPECIALIZATION line p=",l,"  basis=[4]S1=",lift(R),"  [4]S2=",lift(S),"  coefficient=",ratio);
  );
  if(ratios!=[2,3],error("unexpected specialization coefficients ",ratios));
  print("SPECIALIZATION_INDEPENDENCE_PASS rows (1,2),(1,3); #E(F61)=72");
};
CrossCheck(2);
CrossCheck(3);
SpecializationCheck();
quit();
