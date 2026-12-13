function ok = test_epoch_offset(which_code)
% Regression 4: the single-event path in fold_statistics_and_apply_vetoes converts a 1-based
% index to time, while the multi-event path uses 0-based phase lags. Runs NASA's own source
% lines for the single-event path (extracted from the file under test) and NASA's compiled
% fold_phases kernel for the multi-event path, on the same single spike.
  kr_paths(which_code);
  src = fileread(which('fold_statistics_and_apply_vetoes'));
  a = strfind(src, 'ses = correlationTimeSeriesHiRes./normalizationTimeSeriesHiRes;');
  b = strfind(src, 'foldingParameterStruct.cadence1Timestamp ;');
  b = b(find(b > a(1), 1));
  block = src(a(1):b + numel('foldingParameterStruct.cadence1Timestamp ;') - 1);
  sr = 3; cadencesPerDay = 1440 / 29.4243814; superResolutionFactor = sr;
  n = 3000; k = 1501;                                   % spike at MATLAB index 1501 (0-based 1500)
  correlationTimeSeriesHiRes = zeros(n, 1); correlationTimeSeriesHiRes(k) = 10;
  normalizationTimeSeriesHiRes = ones(n, 1);
  foldingParameterStruct.cadence1Timestamp = 55000; tpsResult = struct();
  eval(block);                                          % NASA's single-event lines
  t_single = tpsResult.timeOfFirstTransitInMjd;
  [m, lags] = fold_phases(correlationTimeSeriesHiRes, normalizationTimeSeriesHiRes, 2000, 1, 1);
  [~, i] = max(m);
  t_multi = 55000 + lags(i) / (cadencesPerDay * sr);   % latch_this_period_and_phase's formula
  diff_min = (t_single - t_multi) * 1440;
  ok = abs(diff_min) < 1e-6;
  printf('  epoch (%s): single-event minus multi-event = %.2f minutes\n', which_code, diff_min);
end
