rand('seed',2); randn('seed',2);
n = 20000; c = randn(n,1); nm = 0.5 + rand(n,1); c(5000:5100) = 0; nm(5000:5100) = 0;
P = (1500:23.7:8000)'; args = {c, nm, 0.48, 3, -50, 50, 0.1};
[a1,b1,c1,d1,e1,f1,g1] = fold_periods(P, args{:});
[a2,b2,c2,d2,e2,f2,g2] = fold_periods_nasa(P, args{:});
printf('normal: max rel diff %.2e, min rel diff %.2e, maxLag equal %d/%d, minLag equal %d/%d\n', ...
  max(abs(a1-a2)./max(abs(a2),1)), max(abs(b1-b2)./max(abs(b2),1)), sum(c1==c2), numel(P), sum(d1==d2), numel(P));
cases = {
 'tiny values',      {P(1:3), [1e-46; c(2:end)], [1e-50; nm(2:end)], 0.48, 3, -50, 50, 0.1};
 'huge period',      {[P(1:3); 5e6], c, nm, 0.48, 3, -50, 50, 0.1};
 'hbin zero',        {P(1:3), c, nm, 0.48, 3, -50, 50, 0};
 'reversed hist',    {P(1:3), c, nm, 0.48, 3, 50, -50, 0.1};
 'corr where norm 0',{P(1:3), [1; c(2:end)], [0; nm(2:end)], 0.48, 3, -50, 50, 0.1};
 'step zero',        {P(1:3), c, nm, 0, 3, -50, 50, 0.1};
};
for k = 1:rows(cases)
  printf('case %s: ', cases{k,1});
  try
    [a,b,cc,d,e,f,g] = fold_periods(cases{k,2}{:}); printf('returned %d periods, %d bins\n', numel(a), numel(g));
  catch err
    printf('error: %s\n', err.message);
  end
end
