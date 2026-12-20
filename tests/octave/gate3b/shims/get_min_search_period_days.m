function minSearchPeriodInDays = get_min_search_period_days( tpsModuleParameters, ...
    trialTransitPulseInHours )
% NASA's get_min_search_period_days (tps/search/mfiles, same arithmetic), plus the search-only split used by
% the Vast split-by-duration jobs (scripts/vastcpu_worker.sh, kind ntps): when KR_TPS_SEARCH_DURATIONS lists
% trial pulse durations (hours), every other duration gets NaN here, so compute_multiple_event_statistic takes
% its own "No valid search periods ..., skipping" branch for it (NaN <= x is false). Everything before the
% search (stitching, CDPP/whitening, the positive-outlier haircut, which NASA computes only at the FIRST
% duration and carries forward, the RNG stream) and the pixel-sensitivity-dropout detection (it uses all
% durations) still see the full duration list, exactly as a full run does. Unset: NASA's function unchanged.
  persistent keep
  if isempty(keep)
    s = getenv('KR_TPS_SEARCH_DURATIONS');
    if isempty(s), keep = NaN; else, keep = str2num(s); keep = keep(:)'; end
    if isempty(keep), error('get_min_search_period_days: cannot parse KR_TPS_SEARCH_DURATIONS="%s"', s); end
  end
  if ~(isscalar(keep) && isnan(keep)) && ~any(abs(keep - trialTransitPulseInHours) < 1e-6)
    minSearchPeriodInDays = NaN;
    return
  end
  trialTransitPulseInDays = trialTransitPulseInHours * get_unit_conversion( 'hour2day' ) ;
  minSearchPeriodInDays   = max( trialTransitPulseInDays / tpsModuleParameters.maxDutyCycle, ...
      tpsModuleParameters.minimumSearchPeriodInDays ) ;
end
