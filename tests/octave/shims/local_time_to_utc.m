function dateStringUtc = local_time_to_utc(dateVectorLocal, format)
% Octave stand-in for NASA's local_time_to_utc (common/mfiles/unit_conversion), which converts with Java
% (import java.text.SimpleDateFormat ...): Octave has no `import`, so any call stopped the star with
% "the import function is not yet implemented in Octave". TPS reaches it only through add_alert (alert
% time stamps, e.g. NaN/Inf in a CDPP time series, after which NASA marks that pulse duration invalid and
% carries on). The time stamp never reaches any result, so stars without an alert are unaffected.
% Same inputs as NASA's (date vector(s) or datenum, optional datestr format); output without the trailing 'Z'.
  if size(dateVectorLocal, 2) ~= 6 || max(dateVectorLocal(:, 2)) > 12
    dateVectorLocal = datevec(dateVectorLocal);
  end
  if nargin == 1
    format = 0;
  end
  supportedFormats = [0 13 15 21 30 31];
  if ~ischar(format) && ~ismember(format, supportedFormats)
    error('common:localTimeToUtc:unsupportedFormat', 'local_time_to_utc:  unsupported format requested');
  end
  n = size(dateVectorLocal, 1);
  dateVectorUtc = zeros(n, 6);
  for i = 1:n
    v = dateVectorLocal(i, :);
    tm = struct('year', v(1) - 1900, 'mon', v(2) - 1, 'mday', v(3), 'hour', v(4), 'min', v(5), ...
                'sec', floor(v(6)), 'usec', 0, 'wday', 0, 'yday', 0, 'isdst', -1, 'gmtoff', 0, 'zone', '');
    g = gmtime(mktime(tm));              % local wall-clock time -> seconds since epoch -> UTC
    dateVectorUtc(i, :) = [g.year + 1900, g.mon + 1, g.mday, g.hour, g.min, g.sec];
  end
  % NASA appends a 'Z' (UTC) to the string; Octave's datevec (used by datestr2mjd in add_alert) cannot parse
  % that, so the shim returns the plain UTC string (the only caller in TPS turns it straight into an MJD).
  dateStringUtc = datestr(dateVectorUtc, format);
end
