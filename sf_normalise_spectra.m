function spec = sf_normalise_spectra(cfg, spec)

% SF_NORMALISE_SPECTRA ratio-normalises the segment spectra by the
% grand-average spectrum of the KEPT segments only (spec.keep from
% SF_FLAG_OUTLIERS). Must run after SF_FLAG_OUTLIERS.
% Spectra that are already normalised (or from older cache files without
% the flag) are returned unchanged.
%
% See also SF_PREPARE_SPECTRA, SF_FLAG_OUTLIERS

cfg = sf_defaults(cfg);

if ~isfield(spec, 'normalised') || spec.normalised
    return
end
if ~isfield(spec, 'keep')
    error('sf:normalise', 'Run sf_flag_outliers before sf_normalise_spectra.');
end

if strcmp(cfg.spectra.normalise, 'ratio')
    nfreq = size(spec.pow, 3);
    P = spec.pow;
    P(~repmat(spec.keep, [1 1 nfreq])) = NaN;          % drop outlier segments
    pp = reshape(mean(mean(P, 1, 'omitnan'), 2, 'omitnan'), 1, []);
    clear P
    spec.pow = spec.pow ./ reshape(pp, 1, 1, []);
    spec.pp  = pp;
end
spec.normalised = true;

end