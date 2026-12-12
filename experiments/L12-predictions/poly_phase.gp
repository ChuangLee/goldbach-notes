\\ P5: valuations of k x k minors of (zeta_p^{Q(r,s)}), random R,S subset Z/p; compare with tropical bound T_k (tropical_bound.py)
test(p,name,Q,Tk,trials)={my(Phi=polcyclo(p),z=Mod(x,Phi));
 for(k=1,#Tk, my(mn=10^9,cnt=0,below=0,zero=0);
  for(t=1,trials, my(R=vector(k,i,0),S=vector(k,i,0),pr=numtoperm(p,random(p!)),ps=numtoperm(p,random(p!)));
    for(i=1,k,R[i]=pr[i]-1;S[i]=ps[i]-1);
    my(D=matdet(matrix(k,k,i,j,z^(Q(R[i],S[j])%p))));
    if(D==0,zero++;next);
    my(v=valuation(norm(D),p)); if(v<Tk[k],below++); if(v==Tk[k],cnt++); mn=min(mn,v));
  print(name," p=",p," k=",k,": T_k=",Tk[k],"  min v=",mn,"  #(v=T_k)=",cnt,"/",trials,"  #(v<T_k)=",below,"  #zero minors=",zero))};
setrand(7);
test(37,"xy",(a,b)->a*b,[0,1,3,6,10,15],40);
test(37,"xy(x+y)",(a,b)->a*b*(a+b),[0,1,2,4,7,10,14],60);
test(37,"x^2y^2+xy",(a,b)->a^2*b^2+a*b,[0,1,2,4,6,9,12],60);
test(37,"x^3y+xy^3",(a,b)->a^3*b+a*b^3,[0,1,2,4,6,8,11],60);
test(37,"x^2y",(a,b)->a^2*b,[0,1,3,6,10,15],60);
test(23,"xy(x+y)",(a,b)->a*b*(a+b),[0,1,2,4,7,10,14],60);
quit;
