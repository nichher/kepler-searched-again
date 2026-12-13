% Runs every Octave regression test against NASA's original code and the fixed copies.
% A test should FAIL on the original (bug reproduced) and PASS on the fixed code.
here = fileparts(mfilename('fullpath')); addpath(here);
pkg load statistics
tests = {'test_phase_search', 'test_duration_list', 'test_epoch_offset', 'test_int8_counts'};
bad = 0;
printf('%-22s %-24s %-8s\n', 'test', 'original', 'fixed');
for i = 1:numel(tests)
  r = struct();
  for w = {'original', 'fixed'}
    try
      r.(w{1}) = feval(tests{i}, w{1});
    catch e
      printf('  %s (%s) errored: %s\n', tests{i}, w{1}, e.message); r.(w{1}) = false;
    end
  end
  so = 'pass (bug NOT seen)'; if ~r.original, so = 'fail (bug reproduced)'; end
  sf = 'PASS'; if ~r.fixed, sf = 'FAIL'; bad = bad + 1; end
  if r.original, bad = bad + 1; end
  printf('%-22s %-24s %-8s\n', tests{i}, so, sf);
end
if bad, printf('OCTAVE REGRESSIONS: FAIL (%d)\n', bad); exit(1); else printf('OCTAVE REGRESSIONS: PASS\n'); exit(0); end
