function ok = test_duration_list(which_code)
% Regression 3: compute_trial_transit_durations crashes when the required durations are a
% row vector with two or more missing from the log grid.
  kr_paths(which_code);
  base = struct('searchTrialTransitPulseDurationStepControlFactor', 0.8, ...
                'minTrialTransitPulseInHours', 1.5, 'maxTrialTransitPulseInHours', 15);
  cases = {[3 6 12], [3;6;12], [3 6 12 13 14], [3;6;12;13;14], [2.25 6.75], [2.25;6.75]};
  ok = true;
  for i = 1:numel(cases)
    p = base; p.requiredTrialTransitPulseInHours = cases{i};
    try
      dd = compute_trial_transit_durations(p);
      good = issorted(dd) && numel(unique(dd)) == numel(dd) && all(ismember(cases{i}(:), dd));
      if ~good, ok = false; printf('  duration list (%s): case %d wrong output\n', which_code, i); end
    catch e
      ok = false; printf('  duration list (%s): case %d %s -> error: %s\n', which_code, i, mat2str(cases{i}), e.message);
    end
  end
end
