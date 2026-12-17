\\ Exact symbolic Riemann-Roch determinant for the signed Ciani graph sections,
\\ plus Section 2 gluing, smoothness at t = -1, and section-membership checks.
\\ Tower variable priorities: x (coincidence parameter) > y (> z > t) > w (lambda).
CheckSection2Basics()={
  my(l=w,P=l^6-4*l^5+6*l^4-2*l^3+l^2-2*l+1,D=l*(l-1),F=4*P/D);
  my(H=l*(l-1)^2,BB=l^3+l-1,CC=l^3-l+1);
  if(P-4*D!=(H+1)^2 || P-4*l*D!=(H-1)^2 || BB^2-4*l^3*(l-1)!=CC^2 || BB^2-4*l^4*(l-1)!=P,
     error("section membership identity mismatch"));
  my(a=1,b=2,c=F/2,A1=-(1+l)*a,A2=(2-l)*b,A3=(2*l-1)*c);
  my(d1=(l-1)*a,d2=-l*b,d3=-c,R=d1*d2*d3);
  if(R*((A1/d1)^2+(A2/d2)^2+(A3/d3)^2-1)-2*A1*A2*A3 != F^2,
     error("gluing square parameter mismatch"));
  my(N1=l^3-2*l^2+l+1,N2=l^3+l-1,N3=l^3-4*l^2+3*l-1);
  my(B1=l*a^2,B2=(1-l)*b^2,B3=l*(l-1)*c^2,D12=a*b*N1,D13=a*c*N2/l,D23=b*c*N3/(l-1));
  my(M=subst([B1,D12/2,D13/2; D12/2,B2,D23/2; D13/2,D23/2,B3],l,-1));
  if([M[1,1],M[2,2],M[3,3]]!=[-1,8,578] || [M[1,2],M[1,3],M[2,3]]!=[-3,51/2,153/2],
     error("Ciani matrix at t=-1 mismatch"));
  if(M[1,1]==0 || M[2,2]==0 || M[3,3]==0, error("zero diagonal entry"));
  if(M[1,1]*M[2,2]-M[1,2]^2==0 || M[1,1]*M[3,3]-M[1,3]^2==0 || M[2,2]*M[3,3]-M[2,3]^2==0,
     error("zero principal 2x2 minor"));
  if(matdet(M)==0, error("singular Ciani matrix at t=-1"));
  print("SECTION2_SMOOTHNESS_AND_IDENTITIES_PASS det=",matdet(M));
};
CheckSection2Basics();
RRSymbolic(pair)={
  my(l=w,i0=Mod(t,t^2+1),a0,b,a,ii,M);
  a0=Mod(z,z^2-l+0*i0); M=y^2-l+1+0*a0;
  b=Mod(y,M);a=Mod(a0,M);ii=Mod(Mod(i0,z^2-l+0*i0),M);
  my(mu=b/a,R=[ii*(1+a),1+ii*b,a+b],d=[2*(1+l),2*(l-2),-2*(2*l-1)]);
  my(A=vector(3,j,4*R[j]^3+2*d[j]*R[j]),h=vector(3,j,2*R[j]^2+d[j]/3));
  my(P=l^6-4*l^5+6*l^4-2*l^3+l^2-2*l+1,D=l*(l-1),F=4*P/D,N1=l^3-2*l^2+l+1,N2=l^3+l-1,N3=l^3-4*l^2+3*l-1);
  my(C,H,V,U,G1,G2,den,num,q,z0,W,RX,RY,T,SM,HX,sx,sy,HH=l*(l-1)^2,BB=l^3+l-1,CC=l^3-l+1);
  if(pair==12,U=R[2]+A[2]*(x-R[1])/(A[1]+(h[1]-h[2])*(x-R[1])),U=x/mu*(R[3]+A[3]*(x-R[1])/(A[1]+(h[1]-h[3])*(x-R[1]))));
  print("graph x equation ",pair);
  C=l*U^4-(l-1)*x^4+N1*U^2*x^2+(l-1)*N2*U^2+l*N3*x^2+l^3*(l-1)^3;
  G1=A[1]*(2*l*U^2+N1*x^2+(l-1)*N2)/(x-R[1])^2;
  if(pair==12,G2=A[2]*(-2*(l-1)*x^2+N1*U^2+l*N3)/(U-R[2])^2,G2=A[3]*(2*l^3*(l-1)^3+(l-1)*N2*U^2+l*N3*x^2)/(l*(mu*U-R[3]*x)^2));
  print("gcd starting ",pair);
  H=gcd(numerator(C),numerator(G1-G2)); H=H/pollead(H);
  print("gcd complete ",pair," degree ",poldegree(H));
  if(poldegree(H)!=4 || poldegree(gcd(H,H'))>0,error("not four distinct points"));
  V=Mod(x,H); U=Mod(numerator(U),H)/Mod(denominator(U),H);
  if(poldegree(gcd(H,lift(V-R[1])))>0,error("first input pole"));
  if(pair==12,
    if(poldegree(gcd(H,lift(U-R[2])))>0,error("second input pole")),
    if(poldegree(gcd(H,lift(V)))>0 || poldegree(gcd(H,lift(mu*U-R[3]*V)))>0,
       error("third input pole")));
  my(k=if(pair==12,3,2));
  z0=if(k==3,mu*U/V,U);
  W=if(k==3,(2*l^3*(l-1)^3+(l-1)*N2*U^2+l*N3*V^2)/(l*V^2),-2*(l-1)*V^2+N1*U^2+l*N3);
  RX=F*((A[k]/(z0-R[k])+h[k])/4+(1+l)/3);
  RY=F*A[k]*W/(4*a*b*(z0-R[k])^2);
  print("graph push coordinate complete ",pair);
  if(RY^2!=RX*(RX-F)*(RX-l*F),error("not on curve"));
  T=[1,RX,RY,RX^2,RX*RY];
  if(pair==12,sx=P^2/D^2;sy=P^2*(HH^2-1)/D^3,sx=P*BB^2/(l^4*(l-1)^2);sy=P^2*BB*CC/(l^6*(l-1)^3));
  HX=matdet(matrix(4,4,i,j,polcoeff(lift(RX^(j-1)),i-1,x)));
  if(HX==0,error("four output abscissae not distinct"));
  if(poldegree(gcd(H,lift(RX-sx)))>0,error("fifth point collides"));
  SM=matrix(5,5,i,j, if(i<=4,polcoeff(lift(T[j]),i-1,x),[1,sx,-sy,sx^2,-sx*sy][j]));
  print("RR det starting ",pair);
  if(matdet(SM)!=0,error("exact mismatch"));
  print("EXACT_GRAPH_COORDINATE_PASS ",pair);
};
RRSymbolic(12);
RRSymbolic(13);
quit()
