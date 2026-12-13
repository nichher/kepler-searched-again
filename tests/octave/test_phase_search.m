function ok = test_phase_search(which_code)
% Regression 2: locate_strongest_statistics returns the same transit several times when it
% straddles phase 0/P, then stops early and never examines a real second signal.
  global STUB
  kr_paths(which_code);
  here = fileparts(mfilename('fullpath'));
  addpath(fullfile(here, 'stubs_phase_search'), '-begin');   % synthetic folded statistics
  if strcmp(which_code, 'fixed'), addpath(fullfile(fileparts(fileparts(here)), 'build', 'fixed', 'matlab'), '-begin'); end
  sr = 3; cph = 60 / 29.4243814;
  params = struct('cadencesPerDay', cph * 24, 'superResolutionFactor', sr);
  tps = struct('trialTransitPulseInHours', 6);
  p = (300:0.5:900)'; STUB.periodStat = 3 + 9 * exp(-((p - 600) / 2).^2);
  lag = (0:599)'; L = round(6 * cph) * sr;
  d = min(abs(lag - 0), abs(lag - 600));                    % transit straddles phase 0/P
  STUB.phaseLag = lag;
  STUB.phaseStat = 2 + max(10 * max(0, 1 - d / L), 7 * max(0, 1 - abs(lag - 300) / L));   % + second signal, MES 9
  [mes, ~, pha] = evalc_quiet(@() locate_strongest_statistics(tps, params, p, 1000, 7.1));
  got_second = any(abs(pha - 300) < 2);
  n_near_zero = sum(pha < L | pha > 600 - L);
  ok = got_second && n_near_zero == 1 && numel(mes) == 2;
  % control: transit mid-phase must give one candidate in both versions
  STUB.phaseStat = 2 + 10 * max(0, 1 - abs(lag - 300) / L);
  [mes2, ~, ~] = evalc_quiet(@() locate_strongest_statistics(tps, params, p, 1000, 7.1));
  ok = ok && numel(mes2) == 1;
  printf('  phase search (%s): %d candidates, phases [%s], second signal found: %d\n', which_code, numel(mes), num2str(pha(:)', '%g '), got_second);
  rmpath(fullfile(here, 'stubs_phase_search'));
end
function [a, b, c] = evalc_quiet(f)
  [~, a, b, c] = evalc_wrap(f);
end
function [txt, a, b, c] = evalc_wrap(f)
  txt = ''; [a, b, c] = f();
end
