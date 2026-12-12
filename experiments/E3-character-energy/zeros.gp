\\ Run from this directory. The CSV on stdout retains signed ordinates.
default(realprecision, 22);
p = 10009; g = lift(znprimroot(p)); G = znstar(p,1); base = znconreylog(G,g);
ks = [1,2,17]; T = 360;
print("k,g,gamma");
{
  for (j=1,#ks,
    my(k=ks[j], chi=k*base);
    if(chareval(G,chi,g) != k/(p-1), error("character convention"));
    my(L=lfuninit([G,chi],[T]), zs=lfunzeros(L,[-T,T],24));
    for (i=1,#zs, print(k,",",g,",",zs[i]));
  );
}
quit
