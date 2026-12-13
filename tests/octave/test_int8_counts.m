function ok = test_int8_counts(which_code)
% Regression 5: collect_results_for_dawg_file stores numSesInMes and searchLoopCount as int8,
% which saturates at 127 (transit counts reach hundreds; the search loop runs up to 1000 times).
% Runs the conversion lines taken from the file under test.
  kr_paths(which_code);
  src = fileread(which('collect_results_for_dawg_file'));
  ok = true;
  cases = {'numSesInMes', 300; 'searchLoopCount', 1000};   % 4.9-day planet over 4 years; maxFoldingLoopCount
  for i = 1:rows(cases)
    f = cases{i, 1}; v = cases{i, 2};
    line = regexp(src, ['planetCandidateStruct\.' f '\s*=\s*int\d+\([^;]*\);'], 'match', 'once');
    if isempty(line), error('conversion line for %s not found', f); end
    planetCandidateStruct.(f) = int32(v);
    eval(line);
    got = double(planetCandidateStruct.(f));
    printf('  %s (%s): %d recorded as %d\n', f, which_code, v, got);
    ok = ok && got == v;
  end
end
