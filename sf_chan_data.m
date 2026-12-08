function [X, keep] = sf_chan_data(spec, ichan)

% SF_CHAN_DATA returns the kept segments of one channel as a
% segments x freqs matrix, plus the logical index of kept segments.

nseg = size(spec.pow, 1);
if isfield(spec, 'keep') && ~isempty(spec.keep)
    keep = spec.keep(:, ichan);
else
    keep = true(nseg, 1);
end
X = reshape(spec.pow(keep, ichan, :), nnz(keep), []);

end
