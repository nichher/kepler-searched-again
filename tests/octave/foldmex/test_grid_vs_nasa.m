rand('seed',3); randn('seed',3);
n = 3*65000; c = randn(n,1); nm = 0.5 + rand(n,1); c(50000:50300) = 0; nm(50000:50300) = 0;
P = 1500; ps = P; while P < 1500 + 3000, P = P + min(9 / ceil(n / P), 1); ps(end+1) = P; end; P = ps(:);   % NASA-style grid
[a1,b1,c1,d1,e1,f1,g1] = fold_periods(P, c, nm, 1, 3, -50, 50, 0.1);
[a2,b2,c2,d2,e2,f2,g2] = fold_periods_nasa(P, c, nm, 1, 3, -50, 50, 0.1);
rd = abs(a1 - a2) ./ abs(a2);
printf('%d periods: max MES rel diff max %.2e (>1e-5: %d); max lag differs at %d; min lag differs at %d\n', numel(P), max(rd), sum(rd > 1e-5), sum(c1 ~= c2), sum(d1 ~= d2));
