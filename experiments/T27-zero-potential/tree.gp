\\ Exact computations in Q[y]/Phi_M(1+y), with y=zeta-1.
\\ Run from this directory after weights.py, with gp -fq tree.gp.

start_case(prime, exponent) = {
  pchar = prime; depth = exponent; modulus = prime^exponent;
  ramification = eulerphi(modulus);
  uniformizer = Mod('y, subst(polcyclo(modulus,'y),'y,1+'y));
  root_of_1 = 1+uniformizer;
  nodes = vector(modulus, i, root_of_1^(i-1));
  tot = matrix(5,7);
};

vpi(value) = {
  my(poly = lift(value), best = +oo, c);
  if(poly == 0, return(+oo));
  for(j=0,poldegree(poly),
    c = polcoef(poly,j,'y);
    if(c, best = min(best,ramification*valuation(c,pchar)+j))
  );
  return(best)
};

residue(value) = lift(Mod(polcoef(lift(value),0,'y),pchar));

\\ Lower convex hull. Store [valuation, multiplicity] for strictly positive
\\ slopes of the root distances; zero roots have infinite valuation.
root_depths(shifted) = {
  my(hull = List(), result = List(), n, height, left, right, slope);
  if(vpi(polcoef(shifted,0,'x)) == 0, return(result));
  for(j=0,poldegree(shifted,'x),
    height = vpi(polcoef(shifted,j,'x));
    if(height == +oo, next);
    while(#hull >= 2,
      n = #hull; left = hull[n-1]; right = hull[n];
      if((right[2]-left[2])*(j-right[1]) < (height-right[2])*(right[1]-left[1]), break);
      listpop(hull)
    );
    listput(hull,[j,height])
  );
  if(hull[1][1] > 0, listput(result,[+oo,hull[1][1]]));
  for(j=1,#hull-1,
    left = hull[j]; right = hull[j+1];
    slope = (left[2]-right[2])/(right[1]-left[1]);
    if(slope > 0, listput(result,[slope,right[1]-left[1]]))
  );
  return(result)
};

add_depth(left, right) = if(left==+oo || right==+oo, +oo, left+right);
scale_depth(m, depthval) = if(depthval==+oo, +oo, m*depthval);
potential(roots, cut) = {
  my(total=0);
  for(j=1,#roots, total=add_depth(total,scale_depth(roots[j][2],min(cut,roots[j][1]))));
  return(total)
};
mass(roots, cut, strict) = {
  my(total=0);
  for(j=1,#roots,
    if(if(strict,roots[j][1]>cut,roots[j][1]>=cut), total+=roots[j][2])
  );
  return(total)
};

\\ Totals per family: inputs, Fourier ordinates, exact zeros, profiles with
\\ fractional root depths at a center, nonconstant profiles, positive terminal
\\ corrections (finite or infinite), proper nonempty exceptional node splits.
check_profile(f, tag, expect_k=0, expect_lambda=-1, expected=[]) = {
  my(k = sum(i=1,#f,residue(f[i]) != 0));
  my(poly = Polrev(f,'x), reduced = Polrev(vector(#f,i,Mod(residue(f[i]),pchar)),'x));
  my(lambda = valuation(subst(reduced,'x,'x+1),'x));
  my(values, disks, reconstructed, previous=0, classes, height, base, gain);
  my(child, count, hits, on_shell, shell_hits, has_frac=0);
  if(!k || (expect_k && k!=expect_k) || (expect_lambda>=0 && lambda!=expect_lambda),
    error("incorrect residue support or order", [k,lambda,expect_k,expect_lambda]));
  values = vector(modulus, j, vpi(sum(i=1,#f, f[i]*nodes[1+((i-1)*(j-1))%modulus])));
  if(#expected && values!=expected, error("explicit roots disagree with Fourier sum", [values,expected]));
  if(sum(j=1,modulus,values[j]==+oo)>lambda, error("too many true zeros"));
  disks = vector(modulus, j, root_depths(subst(poly,'x,'x+nodes[j])));
  for(j=1,modulus,
    if(mass(disks[j],0,1)!=lambda, error("Newton root count",j));
    for(i=1,#disks[j], if(disks[j][i][1]!=+oo && denominator(disks[j][i][1])>1, has_frac=1))
  );
  reconstructed = vector(modulus);
  for(h=0,depth-1,
    classes = pchar^h; height = classes;
    for(c=0,classes-1,
      base = potential(disks[c+1],height);
      gain = base-potential(disks[c+1],previous);
      count = 0; hits = 0; shell_hits = 0;
      on_shell = mass(disks[c+1],height,0)-mass(disks[c+1],height,1);
      for(d=0,pchar-1,
        child = c+d*classes;
        my(inner = mass(disks[child+1],height,1));
        count += inner; hits += (inner>0);
        if(d && c==0, shell_hits += (inner>0));
        forstep(xi=child,modulus-1,pchar*classes,
          reconstructed[xi+1] += gain;
          if(reconstructed[xi+1]!=base, error("inconsistent disk truncations"));
          if(values[xi+1]<base || (values[xi+1]>base)!=(inner>0), error("incorrect exceptional child"))
        )
      );
      if(count>mass(disks[c+1],height,0) || hits>min(pchar,lambda), error("child budget"));
      if(height*mass(disks[c+1],height,0)>base, error("truncated potential budget"));
      if(c==0 && shell_hits>min(pchar-1,on_shell), error("radial shell budget"));
      if(hits>0 && hits<pchar, tot[tag,7]++)
    );
    if(sum(j=1,modulus,values[j]>lambda*height) > (modulus/(pchar*classes))*min(lambda,pchar*classes),
      error("too many zeros modulo the tested uniformizer power"));
    previous=height
  );
  for(j=1,modulus,
    gain = potential(disks[j],+oo);
    if(gain!=+oo, gain-=potential(disks[j],previous));
    reconstructed[j] = add_depth(reconstructed[j],gain);
    if(gain>0, tot[tag,6]++)
  );
  if(reconstructed!=values, error("tree potential disagrees with Fourier", [reconstructed,values]));
  tot[tag,1]++; tot[tag,2]+=modulus; tot[tag,3]+=sum(j=1,modulus,values[j]==+oo);
  tot[tag,4]+=has_frac; tot[tag,5]+=(vecmin(values)!=vecmax(values));
};

canonical_lifts() = {
  my(word);
  for(serial=1,pchar^modulus-1,
    word=vector(modulus,i,(serial\(pchar^(i-1)))%pchar);
    check_profile(word,1)
  )
};

stratified_lifts(repeats) = {
  my(coeffs, order);
  for(k=1,modulus,
    for(trial=1,repeats,
      order=numtoperm(modulus,random(modulus!)); coeffs=vector(modulus);
      for(j=1,k, coeffs[order[j]]=1+random(pchar-1));
      for(i=1,modulus,
        coeffs[i] += sum(t=1,4, (random(7)-3)*uniformizer^t)
      );
      check_profile(coeffs,2,k)
    )
  )
};

distance(xi,j) = if(xi==j,+oo,pchar^valuation(xi-j,pchar));

\\ Construct products, retaining their prescribed root distances before
\\ expanding any coefficient. Nonintegral radii avoid equality of valuations.
factored_lifts(repeats) = {
  my(poly, expected, remaining, lambda, j, m, d, length, choice, highest=pchar^(depth-1));
  for(trial=1,repeats,
    lambda=random(modulus); remaining=lambda; poly=1; expected=vector(modulus);
    while(remaining>0,
      j=random(modulus); choice=random(3);
      if(choice==0 || (choice==2 && remaining==1),
        m=1; length=+oo;
        poly *= ('x-nodes[1+j]),
        if(choice==1,
          m=1; length=highest+1+random(3);
          poly *= ('x-nodes[1+j]-uniformizer^length),
          m=2+random(min(4,remaining)-1); d=1+random(m*(highest+2));
          if(d%m==0, d++); length=d/m;
          poly *= (('x-nodes[1+j])^m-uniformizer^d)
        )
      );
      for(xi=0,modulus-1,
        expected[xi+1] = add_depth(expected[xi+1],scale_depth(m,min(distance(xi,j),length)))
      );
      remaining-=m
    );
    if(lambda+1<modulus && trial%2, poly*=1+uniformizer*'x);
    check_profile(vector(modulus,i,polcoef(poly,i-1,'x)),3,0,lambda,expected)
  )
};

\\ At a splitting height use a quadratic with no residual root in F_p.
\\ Every center and every height are exercised deterministically.
boundary_packets() = {
  my(linear=(pchar==2), constant=if(pchar==5,2,1), length, local_x, poly, expected);
  for(h=0,depth-1,
    length=pchar^h;
    for(j=0,modulus-1,
      local_x='x-nodes[1+j];
      poly=local_x^2+linear*uniformizer^length*local_x+constant*uniformizer^(2*length);
      expected=vector(modulus,i,2*min(length,distance(i-1,j)));
      check_profile(vector(modulus,i,polcoef(poly,i-1,'x)),5,0,2,expected)
    )
  )
};

sharp_lift(k, lambda, original) = {
  my(reduced=Polrev(vector(#original,i,Mod(original[i],pchar)),'x), unit_part, poly, subset);
  my(expected=vector(modulus), coefs);
  unit_part = lift(reduced / ('x-1)^lambda);
  poly=unit_part; subset=numtoperm(modulus,random(modulus!));
  for(i=1,lambda,
    poly*=('x-nodes[subset[i]]);
    for(xi=0,modulus-1, expected[xi+1]=add_depth(expected[xi+1],distance(xi,subset[i]-1)))
  );
  coefs=vector(modulus,i,polcoef(poly,i-1,'x));
  if(vector(modulus,i,residue(coefs[i]))!=original, error("extremizer reduction changed"));
  if(sum(j=1,modulus,expected[j]==+oo)!=lambda, error("extremizer prescribed zeros"));
  check_profile(coefs,4,k,lambda,expected)
};

parse_uint(s) = {
  my(chars=Vecsmall(s), n=0);
  if(!#chars, error("empty integer"));
  for(j=1,#chars,
    if(chars[j]<48 || chars[j]>57, error("nondecimal integer"));
    n=10*n+(chars[j]-48)
  );
  return(n)
};

run_cases() = {
  my(primes=[2,2,3,5,3], powers=[2,3,2,2,3], entries=readstr("extremizers.tsv"));
  my(row, data, word);
  setrand(27002);
  for(case=1,#primes,
    start_case(primes[case], powers[case]);
    if(modulus<=9,canonical_lifts());
    stratified_lifts(8); factored_lifts(100); boundary_packets();
    for(line=2,#entries,
      row=strsplit(entries[line],"\t");
      if(parse_uint(row[1])==modulus,
        word=vector(modulus,i,0);
        data=strsplit(row[4],","); for(i=1,modulus,word[i]=parse_uint(data[i]));
        sharp_lift(parse_uint(row[2]),parse_uint(row[3]),word)
      )
    );
    print("M=",modulus," rows: canonical / stratified / factored / sharp / boundary");
    for(rowid=1,5, print(Vec(tot[rowid,])))
  )
};

iferr(run_cases(), E, print("FAILED ",errname(E)," ",E); quit(1));
quit;
