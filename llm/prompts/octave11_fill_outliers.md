NASA's Kepler TPS MATLAB code runs fine under GNU Octave 8.4, but under Octave 11.1 every star fails with:

error: fill_outliers: function called with too many inputs
error: called from
    fill_outliers
    augment_outlier_vectors at line 123 column 6
    adjust_wavelet_object_for_transits at line 77 column 5
    fold_statistics_and_apply_vetoes>compute_and_apply_vetoes at line 910 column 10

fill_outliers is a private function of the old-style class @waveletClass (in @waveletClass/private/),
declared with 6 inputs; augment_outlier_vectors (a method of @waveletClass) calls it with 6 inputs.
There is exactly one fill_outliers.m on the path. Same error with or without our extra path entries.

Using the files below, find the most likely cause. Consider: Octave 11 changes to old-style @class
dispatch and private-function resolution; a function inside fill_outliers.m (subfunction, nested
call) that itself is called with too many inputs (the error names the callee, and Octave may report
the enclosing frame); argument-count checks (nargin/narginchk/inputParser/validateattributes) that
changed; varargout/varargin; functions with the same name as new Octave 11 builtins. Quote the exact
lines. Then give the smallest source-level workaround that keeps behaviour identical on Octave 8,
as a unified diff against these files.
