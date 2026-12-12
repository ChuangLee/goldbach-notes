\\ L13: 2-D Fourier kernel zeta_p^{<x,y>} on (Z/p)^2. Flat-limit prediction (multivariate): generic k x k minor has
\\ v_pi = sum of the first k entries of the degree sequence 0,1,1,2,2,2,3,3,3,3,... = [0,1,2,4,6,8,11,14,17,20]
\\ modes: 0 random points; 1 rows on a line (expect C(k,2)); 2 rows on a conic x2=x1^2 (expect sum of 0,1,1,2,2,3,3,4,4.. = Hilbert function of conic)
val2(p,R,S)={my(k=#R,D=matdet(matrix(k,k,i,j,Mod(1,p)*(1-t)^((R[i][1]*S[j][1]+R[i][2]*S[j][2])%p)))); D=lift(D)%(t^(p-1)); if(D==0,-1,valuation(D,t))};
rp(p,k,mode)={my(L=List(),a=random(p),b=random(p),c=1+random(p-1)); while(#L<k, my(u=random(p),pt=if(mode==0,[random(p),random(p)], if(mode==1,[u,(a+c*u)%p],[u,(u^2)%p]))); if(!setsearch(Set(L),pt), listput(L,pt))); Vec(L)};
setrand(3); p=eval(getenv("PP")); TR=eval(getenv("TR"));
{for(mode=0,2, for(k=2,9, my(h=Map(),keys); for(tt=1,TR, my(v=val2(p,rp(p,k,mode),rp(p,k,0))); mapput(h,v,if(mapisdefined(h,v),mapget(h,v),0)+1));
   keys=Vec(h); print("p=",p," row-mode=",mode," k=",k,": valuation histogram (v:count; -1 = zero or >=p-1) ",vector(#keys,i,[keys[i],mapget(h,keys[i])]))));}
quit;
