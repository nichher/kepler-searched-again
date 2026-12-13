function [b, stats] = robustfit(X, y)
% Minimal bisquare IRLS stand-in for MATLAB's robustfit (adds intercept column).
  y = y(:); A = [ones(numel(y),1) X];
  b = A \ y; w = ones(size(y));
  for it = 1:50
    r = y - A*b;
    s = median(abs(r - median(r))) / 0.6745; if s == 0, s = eps; end
    u = r / (4.685 * s); w = (abs(u) < 1) .* (1 - u.^2).^2;
    W = sqrt(w); bn = (A .* W) \ (y .* W);
    if norm(bn - b) < 1e-10 * (1 + norm(b)), b = bn; break; end
    b = bn;
  end
  r = y - A*b; stats.s = max(sqrt(sum(w .* r.^2) / max(sum(w) - numel(b), 1)), eps);
end
