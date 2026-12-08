function fp = sf_fingerprint(cfg, data)

% SF_FINGERPRINT runs the complete spectral fingerprint pipeline on clean,
% continuous FieldTrip data:
%
%   1. SF_PREPARE_SPECTRA  segment spectra          (cache: cfg.dir.spectra)
%   2. SF_FLAG_OUTLIERS    remove noisy segments
%   3. SF_NCLUSTERS        number of clusters       (cache: cfg.dir.nclust)
%   4. SF_CLUSTER          cluster spectra          (cache: cfg.dir.fingerprint)
%   5. SF_PEAKS            peaks per cluster and band
%
% Use as
%   fp = sf_fingerprint(cfg, data)
% where data is a continuous FieldTrip raw data structure (ft_preprocessing)
% and cfg is described in SF_DEFAULTS.
%
% Steps 1, 3 and 4 are slow and are cached in the folders cfg.dir.* (file
% names from cfg.sub). A cache is only reused if data and settings are
% unchanged, so changing cfg.peaks.* re-runs only step 5. Use a different
% set of folders to keep different analysis versions apart.
%
% The complete cfg (defaults filled in) is saved in
% <cfg.dir.fingerprint>/sub<cfg.sub>_cfg.mat, so that the peaks can be
% redone later without the original script: see SF_FINGERPRINT_REDO_PEAKS.
%
% Output (struct)
%   fp.spec     = segment spectra (without .pow if cfg.keepspectra = 'no')
%   fp.nclust   = output of SF_NCLUSTERS
%   fp.clu      = output of SF_CLUSTER
%   fp.peaks    = output of SF_PEAKS
%   fp.freq     = frequency axis
%   fp.label    = channel labels
%   fp.cfg      = the full cfg (defaults filled in)
%
% If cfg.save is set, fp is also saved to that file.
%
% See also SF_DEFAULTS, SF_PEAKS, SF_FINGERPRINT_REDO_PEAKS

cfg = sf_defaults(cfg);

spec        = sf_prepare_spectra(cfg, data);
spec        = sf_flag_outliers(cfg, spec);
spec        = sf_normalise_spectra(cfg, spec);
nclust      = sf_nclusters(cfg, spec);
clusters    = sf_cluster(cfg, spec, nclust);
peaks       = sf_peaks(cfg, clusters);

% save the full cfg next to the clusters (for SF_FINGERPRINT_REDO_PEAKS)
cfgfile = sf_cachefile(cfg, 'cfg');
if ~isempty(cfgfile)
    cfgrun     = cfg;
    cfgrun.sub = '';                 % run-level cfg, identical for all subjects
    cfgrun.save = '';

    same = false;
    if exist(cfgfile, 'file')
        S    = load(cfgfile, 'cfg');
        same = isfield(S, 'cfg') && sf_sigmatch(S.cfg, cfgrun);
    end

    if ~same
        outdir = fileparts(cfgfile);
        if ~isempty(outdir) && ~exist(outdir, 'dir'), mkdir(outdir); end
        S2 = struct('cfg', cfgrun);
        save(cfgfile, '-struct', 'S2', '-v7');
    end
end

if strcmp(cfg.keepspectra, 'no')
    spec = rmfield(spec, 'pow');
end

fp        = struct();
fp.spec   = spec;
fp.nclust = nclust;
fp.clu    = clusters;
fp.peaks  = peaks;
fp.freq   = clusters.freq;
fp.label  = clusters.label;
fp.cfg    = cfg;

if ~isempty(cfg.save)
    outdir = fileparts(cfg.save);
    if ~isempty(outdir) && ~exist(outdir, 'dir'), mkdir(outdir); end
    save(cfg.save, 'fp', '-v7.3');
    if cfg.verbose, fprintf('Fingerprint saved to %s\n', cfg.save); end
end

end
