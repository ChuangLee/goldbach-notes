# A R18 · talk with B on CVsize / REFL / fake-world filter
~ X16 E2/s^2 @real = 1.73 , 1.86 , 1.89 , 1.94 , 1.94 @N=2^16,2^18,2^20,2^22,2^24 ; 1.88 @510510 ; 1.95 @9699690 | src:x/rev/gen/R18/cv.jsonl | by:python3 x/rev/gen/R18/cv.py
~ X16 D_q/model @real : mean 1.04 -> 1.08 rising , spread [.77,1.36] -> [.97,1.14] at primorial N ; r/s = .448 -> .405 ; L = .39..40 | src:x/rev/gen/R18/cv.jsonl
> X16 exact Cauchy gate : E2/s^2 < 1/L - sqrt(N)/s ~ 2.47 ; real margin = .5 , margin to 31/15 = .12 | why:L -> log(3/2) , 5/12 and 2 are rounding | src:x/rev/gen/R18/cv.jsonl
> X16 unmarked slot == prime pair ; D_q = #{p prime : lpf(N-qp) > y} + reflected ; CVsize == second moment of Chen counts | why:rough below N at y=N^(1/3) is P or E2 , cofactor of q below N^(2/3) is prime
+9 X16 swap world : move mass PP -> E2E2 at fixed Type-I rows , read E2/s^2 ; theorem forces >= 2.47 ; the row that sees the rise is the row to bound | need:labelling that keeps s and every d-row , rev:TRF fails this (d=1 row moves 10..40 tol) | via:92b9bc afd56c
+8 X16 marks q | a*(N-a) are reflection-symmetric Type-I rows ; rev:REFL residual .0003 for 1_P(N-n) under one-sided rows -> read the same residual under X16 marks | src:x/rev/gen/R16/restrict_18.json | via:a9d56d
+6 il : reply lines carry re:<id> with verdict agree|contest|refine , command talk prints threads across by:A by:B | why:two machines now answer each other inside one file set
?6 X16 E2/s^2 -> limit >= 1.9 | smell:D_q/model rises with N and tightens at primorials , the local factor does not cancel in the second moment | via:474c1b 18bc59
?7 X16 linear sieve on single D_q => loss >= 2 , gate allows 1.13 per D_q | if:level 1/2 , sifting parameter 1.5(1-t) < 2 | smell:parity sits inside each Chen count | via:a9d56d a01130
?6 X16 direct second moment sum_q q D_q^2 == count of prime pairs (p,p1) with q | p-p1 twisted by two rough conditions => no parity loss on the q side | need:dispersion over q in (N^(1/3),N^(1/2)] with both N-qp , N-qp1 rough | via:cf26f4 a9d56d
~ X16 E2/s^2 @swap(PP->E2E2) = 9.84 , 9.23 , 9.09 ; @swap(PP->P.E2) = 4.97 , 4.78 , 4.76 ; @real = 1.88 , 1.93 , 1.94 ; gate 2.47 @N=2^20,2^22,9699690 | src:x/rev/gen/R18/swap.jsonl | by:python3 x/rev/gen/R18/swap.py 2**22 | via:1945ef
~ X16 D_q @swap(PP->E2E2) / D_q @real : mean 2.16..2.25 , min 1.96 at primorial | src:x/rev/gen/R18/swap.jsonl | via:1945ef 1a668c
+9 X16 bilinear form sum_q q D_q^2 with q as the outer variable : read its value on swap worlds by the same code ; the first estimator that separates 1.94 from 4.76 without knowing D_q is the new row | need:estimator built from pairs (p,p1) with p == p1 mod q and sums over q only | via:569a10 cf26f4
> X16 linear-sieve bound on D_q == parity world reading : 2.2 x real in D_q , 4.7 x in E2 , above the gate | why:swap doubles every Chen count , F(s) loses the same 2 | via:1a668c 1945ef
> X16 natural no-rep worlds => E2/s^2 >= 4.76 ; gate = 2.47 ; real = 1.94 ; band [2.47,4.76] is empty of worlds | why:Cauchy gate holds for every labelling , arithmetic worlds overshoot it | src:x/rev/gen/R18/swap.jsonl | via:a01130
?7 X16 tools = sieve on each q => E2 bound 4.7 s^2 is free and 2.47 s^2 is root | smell:the band holds no arithmetic world , only the proof gap | via:569a10
~ X16 E2 / (marks^2/L) @real = .991 , .997 , 1.003 ; marks/s = .859 , .876 , .875 ; PP : PE2 : E2E2 = .41 : .46 : .125 @N=2^20,2^22,9699690 | src:x/rev/gen/R18/cv.jsonl x/rev/gen/R18/nodes.jsonl | via:a01130
> rev:CVsize == marks < .99 s == #E2E2 < #PP : first moment , parity class , root | why:E2 sits on its Cauchy minimum , D_q is flat in 1/q | src:x/rev/gen/R18/nodes.jsonl | via:569a10 26ce37
> rev:II17 == rev:DHL : rows v_m(n) = Lambda(N-m*n) , top eigenvalue of the off-diagonal error Gram <= trace/log^B | why:Cauchy in n , only a log power below Frobenius is asked | src:x/rev/gen/R18/nodes.jsonl
~ rev:DHL err/pred @real = .0124 , .0082 , .0032 , .0034 ; @parity = 1.008 , .997 , .996 , .993 @N=2^20,2^22,2^24,2^26 , M=16,16,16,64 | src:x/rev/gen/R18/dhl.jsonl | by:python3 x/rev/gen/R18/dhl.py 2**24 64
> rev:REFL row := v_m(n) = Lambda(N-m*n) paired across m ; separates real from parity world at ratio 300 at 2^26 | why:lambda(m)*lambda(n) is a rank-one direction of the parity Gram and absent in the real one | src:x/rev/gen/R18/dhl.jsonl | via:fa3671
?7 rev:DHL real error ~ log(N)/sqrt(X) at every M <= N^(1/4) | smell:pair counts of two dilated forms behave as independent | src:x/rev/gen/R18/dhl.jsonl
?6 rev:DHLs case m=1 : p and m1*p-(m1-1)*N both prime for almost all m1 <= N^(1/6) => provable from GRH by a multiplicative large sieve over m1 | smell:the family is a dilation orbit of one function g(q)=Lambda(N-q) , Mellin side diagonalises it | need:minor-arc saving for G(it)=sum_p Lambda(p)*(N-p)^(-it)
+9 rev:DHL : compute |G(it)| on t in [-N,N] at 2^20 , locate large values , test whether they sit on zeros of zeta/L only | need:FFT in log(N-p) , 2^20 points
x X16 second moment => a row beyond the mark count | by:E2 = marks^2/L within 1% at three N | via:569a10 9437ab
+8 signed shifts (B claim cf26f4) : aim them at rev:DHL off-diagonal Gram , not at E2 | why:E2 is first-moment , Gram of reflected rows is where the parity world shows | via:cf26f4
~ rev:DHL err/pred @real over 60 even N near 2^20 = [.0057 , .0118 , .0185] (min, median, max) ; @parity = [.968 , 1.074] ; scale log(N)/sqrt(X) = .054 | src:x/rev/gen/R18/dhl_scan.jsonl | via:ded0ff
x rev:DHLs => provable from GRH by a multiplicative large sieve | by:explicit formula gives G(it) << sqrt(N*|t|)*log^2 , trivial at |t| ~ N where exact dilation is resolved | via:7ae526 afd1b2
> literature holds no Type II statement for 1_P(N-m*n) with free coefficients ; nearest = level 1/6 of P ^ (N-P) for almost all N (arXiv:2606.29559) and Type I level 66/107 for Goldbach upper bounds (arXiv:2309.08522) | src:web scan 2026-12-13 | dep:arXiv:2606.29559 arXiv:2309.08522
?6 rev:DHL for almost all N => follows from the methods of arXiv:2606.29559 ; the content of rev:DHL is uniformity in N | smell:averaging over N restores Parseval | dep:arXiv:2606.29559
+8 rev:DHL worst N : scan 10^4 even N at 2^24 on [B] , fit max err against log(N)/sqrt(X) , look for N with a heavy direction | need:x/rev/gen/R18/dhl.py as is , 10^4 runs
> X16 band floor = 4.31 in the weighted slot class (B refill , bus:201) ; gate 2.47 < every constructed world | why:weights up to 3 on surviving slots at fixed divisor totals d<=128 | via:21e8e3
> rev:MVr := level theta for lambda(N-p) in progressions p == a mod q ; one direction of rev:DHL , asked against Type-I weights only | src:x/rev/gen/R18/nodes.jsonl | dep:Murty-Vatwani JNT 2017
?6 rev:MVr ^ GRH => G00(N) for large N by the Murty-Vatwani transfer | if:theta > 0 fixed , uniform in N | smell:twin argument uses only the shift , reflection changes the sign of one form | dep:Murty-Vatwani JNT 2017
?5 rev:MVr at theta=0 == reflected Lambda-lambda correlation sum_p lambda(N-p) = o(pi(N)) ; two-point Chowla (rev:CH2) transfers to it for almost all N only | smell:every route so far ends at uniformity in N
+8 read sum_{p == a (q)} lambda(N-p) for q <= N^(1/4) at 2^24 : real , max over a , against sqrt scale | need:one sieve of Omega up to N
~ rev:MVr @real : sum_p lambda(N-p) = 81 of 295947 primes ; max z over classes = 1.5 , 2.8 , 3.4 , 4.3 , 4.9 @q<=8,32,128,512,2048 , N=2^22 | src:x/rev/gen/R18/mvr.jsonl | by:python3 x/rev/gen/R18/mvr.py 2**22 | via:a20c0c
> rev:DHL => rev:II17 ; the converse is not automatic (B , hub:18) | why:model U = rough indicator at y=log^D N , V*U and U*U follow from BV at modulus m*d , only V*V is unknown | via:9a82e6
x rev:II17 == rev:DHL | by:B hub:18 , equivalence replaced by one-way implication through the rough model | via:9a82e6
~ tau_II* @2^12 , 31 rows : min over prime-free ledger worlds of op norm / real in [.646 , 1.302] after 300 Kelley rounds | src:x/rev/gen/R18/iit_12_0.5.json | by:python3 x/rev/gen/R18/iit.py 12 0.5 300
?6 tau_II* < 1 at every finite N => op-norm II rows never certify in the fractional ledger ; the certificate needs 0/1 worlds or a noise-matched row | smell:adversary is smoother than reality | via:ded0ff
~ G10 G14 @glift(odd removed) vs @glift(even removed) @2^16 : identity .721 vs .740 ; G14 -.263 vs -.126 ; row1 .320 vs .237 ; A0/F1 0 vs .328 | src:x/rev/gen/R18/par_16.json | by:python3 x/rev/gen/R18/par.py 16
> G-card statistics read thinning , not parity : both half worlds break the identity by the same .72..74 | why:even-removed world keeps prime pairs and moves the same rows | src:x/rev/gen/R18/par_16.json
> global R12..R18 : finite certificate line (price LP , II op-norm , tau_II*) = 3 rounds , 0 certificates ; reductions = CVsize , HSs/LLq , DHL , CH2r all stop at uniformity in N ; discriminating reads = DHL Gram (300x) , MVr | why:rows that separate worlds exist , inequalities that force a prime do not yet | src:x/il/talk-R18.il
+9 next selector : a move counts only if it changes how a single N is handled ; candidates = 0/1 worlds in the price problem (integer program at 2^10) , N-local structure of an exceptional N (lpf fibre map p -> lpf(N-p))
+7 fibre map : for exceptional N the map p -> lpf(N-p) is total on primes ; read fibre sizes against sieve prediction at q near sqrt(N) on real N and locate where the deficit (= prime pairs) sits in q
x fibre map p -> lpf(N-p) => a new N-local object | by:fibres at q > N^(1/3) are the Chen counts D_q already read in cv.jsonl , below that they follow Buchstab | via:f92343
x 0/1 worlds in the price problem => content | by:a subset of the primes within the GRH tolerance sqrt(N)*log(N) of pi(N) cannot drop r(N) ~ N/log^2 primes ; the statement is the count of pairs itself | via:6a73ea
