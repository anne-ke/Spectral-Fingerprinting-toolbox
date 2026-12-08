function f = sf_cachefile(cfg, step)

% SF_CACHEFILE returns the full path of the cache file of a processing
% step, built from cfg.dir.<step> and cfg.sub. Returns '' if no folder
% was defined for that step (= do not save/load).
%
%   step = 'spectra'     -> <cfg.dir.spectra>/sub<cfg.sub>_spectra.mat
%          'nclust'      -> <cfg.dir.nclust>/sub<cfg.sub>_nclust.mat
%          'fingerprint' -> <cfg.dir.fingerprint>/sub<cfg.sub>_clusters.mat
%          'cfg'         -> <cfg.dir.fingerprint>/cfg.mat
%                           (full cfg of the run, no subject; used by SF_FINGERPRINT_REDO_PEAKS)
%
% cfg must have passed through SF_DEFAULTS.
%
% See also SF_DEFAULTS, SF_FINGERPRINT_REDO_PEAKS

suffix = struct('spectra', 'spectra', 'nclust', 'nclust', ...
    'fingerprint', 'clusters', 'cfg', 'cfg');

if strcmp(step, 'cfg')
    d = cfg.dir.fingerprint;
else
    d = cfg.dir.(step);
end
if isempty(d)
    f = '';
    return
end
if strcmp(step, 'cfg')
    f = fullfile(d, 'cfg.mat');      % one per run, not per subject
    return
end
if isempty(cfg.sub)
    error('sf:name', 'cfg.sub must be set (e.g. 1, 2, etc.) when cfg.dir.%s is defined.', step);
end
f = fullfile(d, ['sub' num2str(cfg.sub) '_' suffix.(step) '.mat']);

end
