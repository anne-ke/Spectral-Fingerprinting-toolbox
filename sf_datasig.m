function sig = sf_datasig(spec)

% SF_DATASIG returns a small struct that identifies the data in spec
% (size, labels, frequencies, kept segments and power checksums). It is
% stored next to cached results so that a cache file is only reused when
% it was made from the same data.
%
% See also SF_SIGMATCH, SF_NCLUSTERS, SF_CLUSTER

sig.size   = size(spec.pow);
sig.label  = spec.label;
sig.freq   = spec.freq;
if isfield(spec, 'keep') && ~isempty(spec.keep)
    sig.keep = spec.keep;
else
    sig.keep = [];
end
p = double(spec.pow(:));
sig.powsum = sum(p);
sig.powsq  = sum(p.^2);

end
