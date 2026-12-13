function ok = test_int8_counts(which_code)
% Regression 5: collect_results_for_dawg_file stores numSesInMes as int8, which saturates at 127.
% Runs the conversion line taken from the file under test.
  kr_paths(which_code);
  src = fileread(which('collect_results_for_dawg_file'));
  line = regexp(src, 'planetCandidateStruct\.numSesInMes\s*=\s*int\d+\([^;]*\);', 'match', 'once');
  planetCandidateStruct.numSesInMes = int32(300);      % e.g. a 4.9-day planet over 4 years
  eval(line);
  ok = double(planetCandidateStruct.numSesInMes) == 300;
  printf('  transit count (%s): 300 transits recorded as %d\n', which_code, double(planetCandidateStruct.numSesInMes));
end
