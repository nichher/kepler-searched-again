function idx = local_max(x)
% Stand-in for NASA's local_max, which is called by TPS (compute_cdpp_time_series) but is
% NOT in NASA's open-source release. Assumed semantics: indices of interior local maxima,
% x(i) > x(i-1) and x(i) >= x(i+1) (first sample of a plateau), as a column vector.
% It only affects the positive-outlier haircut; the assumption is flagged in gate 3b results.
  x = x(:);
  if numel(x) < 3, idx = zeros(0, 1); return, end
  idx = find(x(2:end-1) > x(1:end-2) & x(2:end-1) >= x(3:end)) + 1;
end
