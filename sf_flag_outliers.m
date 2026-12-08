function spec = sf_flag_outliers(cfg, spec)

% SF_FLAG_OUTLIERS marks noisy segments per channel. A segment is flagged
% when the z-score of its mean power (across frequencies, relative to all
% segments of that channel) exceeds cfg.outliers.zcutoff.
%
% Use as
%   spec = sf_flag_outliers(cfg, spec)
%
% Adds to spec
%   spec.keep     = segments x channels logical, true = segment is used
%   spec.nremoved = 1 x channels, number of segments removed
%
% Because this is done once and stored, the cluster assignments in
% sf_cluster can always be mapped back onto the original segments.
%
% See also SF_DEFAULTS, SF_PREPARE_SPECTRA

if any(isnan(spec.pow(:)))
    error('sf:nan', 'spec.pow contains NaNs; fix the spectra before flagging outliers.');
end

cfg = sf_defaults(cfg);
o   = cfg.outliers;

[nseg, nchan, nfreq] = size(spec.pow);
keep = true(nseg, nchan);

% provisional normalisation for the outlier measure only (all-segment pp);
% the final normalisation happens later in sf_normalise_spectra
ref = ones(1, 1, nfreq);
if isfield(spec, 'normalised') && ~spec.normalised && strcmp(cfg.spectra.normalise, 'ratio')
    ref = reshape(spec.pp, 1, 1, []);
end

if ~strcmp(o.tail, 'none') && isfinite(o.zcutoff)
    for ichan = 1:nchan
        m = mean(reshape(spec.pow(:, ichan, :) ./ ref, nseg, []), 2);
        z = (m - mean(m)) ./ std(m);
        switch o.tail
            case 'upper'
                keep(:, ichan) = ~(z > o.zcutoff);
            case 'both'
                keep(:, ichan) = ~(abs(z) > o.zcutoff);
        end
    end
end

spec.keep     = keep;
spec.nremoved = sum(~keep, 1);

if cfg.verbose
    fprintf('Noisy segments removed per channel: %d to %d (of %d)\n', ...
        min(spec.nremoved), max(spec.nremoved), nseg);
end

end
