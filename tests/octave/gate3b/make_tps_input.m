function s = make_tps_input(table_file, report_file, kepler_id)
% Build a NASA tpsInputStruct (SOC 9.3 / DR25 format) for one star from
%   table_file : output of tools/export_tps.py (one row per cadence)
%   report_file: NASA's Q01-to-Q17_TPS pipeline report (parameter values)
% Indices are 0-based, as the Java side would send them; validate_tps_input_structure adds 1.
  T = [];
  fb = [table_file '.f64'];   % speed (KR_TABLE_BIN=1, tools/export_tps.py): the same doubles, written as binary
  if exist(fb, 'file') == 2
    fid = fopen(fb, 'r'); B = fread(fid, Inf, 'double', 0, 'ieee-le'); fclose(fid);
    if mod(numel(B), 10) == 0 && ~isempty(B), T = reshape(B, [], 10); end
  end
  if isempty(T), T = load(table_file); end
  cad = T(:,1); t0 = T(:,2); tm = T(:,3); t1 = T(:,4);
  flux = T(:,5); sig = T(:,6); tgap = T(:,7) ~= 0; cgap = T(:,8) ~= 0; q = T(:,9); qual = T(:,10);
  n = numel(cad);
  P = read_pipeline_report(report_file);

  s.tpsModuleParameters = P.tps_full_;
  s.gapFillParameters = P.gapFill;
  s.harmonicsIdentificationParameters = P.tpsHarmonicsIdentification;
  s.bootstrapParameters = P.bootstrap;
  s.taskTimeoutSecs = 1e6;
  s.tasksPerCore = 1;
  s.skyGroup = 0;

  ct.startTimestamps = t0; ct.midTimestamps = tm; ct.endTimestamps = t1;
  ct.gapIndicators = cgap;
  ct.requantEnabled = true(n,1);
  ct.cadenceNumbers = cad;
  z = false(n,1);
  ct.isSefiAcc = z; ct.isSefiCad = z; ct.isLdeOos = z; ct.isFinePnt = ~cgap; ct.isMmntmDmp = bitand(qual,32) ~= 0;
  ct.isLdeParEr = z; ct.isScrcErr = z;
  ct.quarters = q;
  ct.lcTargetTableIds = max(q, 0);                % one target table per quarter; 0 in inter-quarter gaps
  f.attitudeTweakIndicators   = bitand(qual,1) ~= 0;
  f.safeModeIndicators        = bitand(qual,2) ~= 0;
  f.earthPointIndicators      = bitand(qual,8) ~= 0;
  f.coarsePointIndicators     = bitand(qual,4) ~= 0;
  f.argabrighteningIndicators = bitand(qual,16) ~= 0;
  f.excludeIndicators         = bitand(qual,128) ~= 0;
  f.planetSearchExcludeIndicators = z;
  ct.dataAnomalyFlags = f;
  s.cadenceTimes = ct;

  % roll times: one entry per quarter start (only validated by TPS, not used in the search)
  uq = unique(q(q > 0))';
  firstIdx = arrayfun(@(k) find(q == k, 1), uq);
  r.mjds = tm(firstIdx); r.seasons = mod(uq(:) + 2, 4); r.rollOffsets = zeros(numel(uq),1);
  r.fovCenterRas = 290.6688 * ones(numel(uq),1); r.fovCenterDeclinations = 44.4952 * ones(numel(uq),1);
  r.fovCenterRolls = zeros(numel(uq),1);
  s.rollTimeModel = r;

  tg.keplerId = kepler_id;
  d.keplerMag = 12.9; d.validKeplerMag = true; d.raHours = 19.2; d.decDegrees = 41.1;
  d.ccdModule = 0; d.ccdOutput = 0; d.crowdingMetric = ones(1, numel(uq)); d.flux_fraction = ones(1, numel(uq));
  tg.diagnostics = d;
  flux(tgap) = 0; sig(tgap) = -1;
  tg.fluxValue = flux; tg.uncertainty = sig;
  tg.gapIndices = find(tgap) - 1;                  % 0-based
  tg.fillIndices = zeros(0,1); tg.outlierIndices = zeros(0,1); tg.discontinuityIndices = zeros(0,1);
  tg.quarterGapIndicators = false(1, 17);
  s.tpsTargets = tg;
end
