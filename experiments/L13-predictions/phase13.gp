\\ L13 / P3: valuations of k x k minors of (zeta_p^{Q(r,s)}) computed in O/p = F_p[t]/t^(p-1) (zeta -> 1-t); exact when v < p-1.
\\ modes: 0 random R,S; 1 R,S arithmetic progressions; 2 R=S random; 3 R symmetric (r,-r pairs) S random; 4 R,S contain 0
pick(p,k,mode,which)={my(pr=numtoperm(p,random(p!)),R=vector(k,i,pr[i]-1));
  if(mode==1, my(a=random(p),d=1+random(p-1)); R=vector(k,i,(a+(i-1)*d)%p));
  if(mode==3 && which==1, R=vector(k,i, if(i%2, pr[(i+1)\2]-1, (p-(pr[i\2]-1))%p)); if(#Set(R)<k, R=vector(k,i,pr[i]-1)));
  if(mode==4, R[1]=0; for(i=2,k, if(R[i]==0, R[i]=pr[k+1]-1)));
  R};
val(p,Q,R,S)={my(k=#R,D=matdet(matrix(k,k,i,j,Mod(1,p)*(1-t)^(Q(R[i],S[j])%p))));
  D=lift(D)%(t^(p-1)); if(D==0, -1, valuation(D,t))};
deg(M)={my(k=#M); for(i=1,k,for(j=i+1,k, if(M[i,]==M[j,] || M[,i]==M[,j], return(1)))); 0};
test(p,name,Q,Tk,trials,mode)={
 for(k=2,#Tk, if(Tk[k]>=p-1, next); my(mn=10^9,eq=0,below=0,big=0,bigdeg=0,hist=Map());
  for(tt=1,trials, my(R=pick(p,k,mode,1),S=if(mode==2,R,pick(p,k,mode,2)),v=val(p,Q,R,S));
    if(v<0, big++; if(deg(matrix(k,k,i,j,Q(R[i],S[j])%p)), bigdeg++); next);
    if(v<Tk[k],below++; print("  VIOLATION ",name," p=",p," R=",R," S=",S," v=",v)); if(v==Tk[k],eq++); mn=min(mn,v));
  print(name," p=",p," mode=",mode," k=",k,": T_k=",Tk[k]," min v=",mn," eq=",eq,"/",trials," below=",below," (v>=p-1 or zero)=",big," of which equal rows/cols=",bigdeg))};
setrand(13);
L={[ ["xy",(a,b)->a*b,[0,1,3,6,10,15,21,28]],
    ["xy(x+y)",(a,b)->a*b*(a+b),[0,1,2,4,7,10,14,19]],
    ["x^2y^2+xy",(a,b)->a^2*b^2+a*b,[0,1,2,4,6,9,12,16]],
    ["x^3y+xy^3",(a,b)->a^3*b+a*b^3,[0,1,2,4,6,8,11,14]],
    ["x^2y",(a,b)->a^2*b,[0,1,3,6,10,15,21,28]],
    ["x^2y+xy^2+xy",(a,b)->a^2*b+a*b^2+a*b,[0,1,2,4,7,10,14,19]],
    ["x^3y^2+x^2y^3",(a,b)->a^3*b^2+a^2*b^3,[0,1,2,4,6,8,11,14]],
    ["x^2y^2+x^2y+xy^2",(a,b)->a^2*b^2+a^2*b+a*b^2,[0,1,2,4,6,9,12,16]],
    ["x^2y+y^2",(a,b)->a^2*b+b^2,[0,1,3,6,10,15,21,28]],
    ["x^3+y^3+xy [designed: pure terms]",(a,b)->a^3+b^3+a*b,[0,1,3,5,8,12,16,21]],
    ["x^2+y^2 [designed: rank one]",(a,b)->a^2+b^2,[0,2,6,12,20,30,42,56]],
    ["x^2y^2+2x^2y+2xy^2+4xy [designed: translate of x^2y^2]",(a,b)->a^2*b^2+2*a^2*b+2*a*b^2+4*a*b,[0,1,2,4,6,9,12,16]] ]};
P=eval(getenv("PP")); TR=eval(getenv("TR")); MD=eval(getenv("MD"));
for(i=1,#L, test(P,L[i][1],L[i][2],L[i][3],TR,MD));
quit;
