% Test: NASA's add_alert works under Octave with the local_time_to_utc shim (tests/octave/shims).
% Before the shim, add_alert stopped TPS with "the import function is not yet implemented in Octave"
% (35 main-run stars failed at the octave step this way). Run: octave --no-gui tests/octave/test_alert_time_shim.m
here = fileparts(mfilename('fullpath'));
addpath(here); kr_paths('original');
a = add_alert([], 'warning', '  Nan or Inf detected  ');
assert(numel(a) == 1 && strcmp(a.severity, 'warning') && strcmp(a.message, 'Nan or Inf detected'));
assert(isfinite(a.time) && abs(a.time - (time() / 86400 + 40587)) < 1 / 24 + 1e-3);   % MJD of now (UTC), within an hour
a = add_alert(a, 'error', 'second');
assert(numel(a) == 2);
s = local_time_to_utc([2010 1 2 3 4 5]);
setenv('TZ', 'UTC');
assert(strcmp(local_time_to_utc([2010 1 2 3 4 5], 31), '2010-01-02 03:04:05'));
disp('test_alert_time_shim: ok');
