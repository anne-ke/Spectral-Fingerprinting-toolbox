function fp = sf_fingerprint_redo_peaks(cfgnew)

% SF_FINGERPRINT_REDO_PEAKS redoes only the peak extraction of a spectral
% fingerprint run that was saved earlier, and returns the same fp structure
% as SF_FINGERPRINT. No data are needed and nothing slow is recomputed.
%
% The settings of the original run (cfg.spectra, cfg.outliers, cfg.nclust,
% cfg.cluster, cfg.peaks, ...) are loaded from the saved cfg of that run, so
% they cannot get out of sync with the saved spectra and clusters. Only the
% changes are given here.
%
% Use as
%   cfgnew = [];
%   cfgnew.dir.fingerprint = fullfile(DIR.results, 'fingerprint', runname);
%   cfgnew.sub             = 1;
%   cfgnew.peaks.minprom   = 0.03;      % only what should change
%   cfgnew.peaks.choose    = 'highamp';
%   fp = sf_fingerprint_redo_peaks(cfgnew);
%
% Required
%   cfgnew.dir.fingerprint = folder of the run (as in the original run)
%   cfgnew.sub             = subject, as in the original run
%
% Optional
%   cfgnew.peaks.*         = any cfg.peaks option; they replace the saved
%                            ones field by field, all others stay as in the
%                            original run
%   cfgnew.dir.spectra, cfgnew.dir.nclust = only if the folders were moved
%   cfgnew.save            = file name to save the new fp (default: not saved,
%                            an earlier fp file is never overwritten)
%   cfgnew.verbose, cfgnew.keepspectra
%
% Other fields (spectra, outliers, nclust, cluster, seed) cannot be changed
% here, because the saved clusters were made with the original ones. They are
% ignored with a warning. Use SF_FINGERPRINT for that.
%
% What is loaded
%   <dir.fingerprint>/sub<N>_clusters.mat  clusters (required)
%   <dir.fingerprint>/sub<N>_cfg.mat       cfg of the run (written by SF_FINGERPRINT)
%   <dir.spectra>/sub<N>_spectra.mat       spectra (to rebuild fp.spec)
%   <dir.nclust>/sub<N>_nclust.mat         repetitions of the k search
%
% If the cfg file does not exist (run made with an older version), a reduced
% fp is returned (fp.spec and fp.nclust contain only what is stored in the
% cluster file) and all cfg.peaks options not given in cfgnew take their
% DEFAULT values, which may differ from the original run. Running
% SF_FINGERPRINT once for that subject (everything is loaded from the caches)
% writes the cfg file.
%
% See also SF_FINGERPRINT, SF_PEAKS, SF_DEFAULTS, SF_CACHEFILE

% --- what identifies the run
if ~isfield(cfgnew, 'dir') || ~isfield(cfgnew.dir, 'fingerprint') || isempty(cfgnew.dir.fingerprint)
    error('sf:redo', 'cfgnew.dir.fingerprint (folder of the saved run) must be set.');
end
if ~isfield(cfgnew, 'sub') || isempty(cfgnew.sub)
    error('sf:redo', 'cfgnew.sub must be set.');
end

ident = sf_defaults(struct('dir', struct('fingerprint', cfgnew.dir.fingerprint), ...
    'sub', cfgnew.sub));
cluefile = sf_cachefile(ident, 'fingerprint');
cfgfile  = sf_cachefile(ident, 'cfg');

if ~exist(cluefile, 'file')
    error('sf:redo', 'No saved clusters found: %s', cluefile);
end
C   = load(cluefile, 'clu');
clu = C.clu;

% --- cfg of the original run
full = exist(cfgfile, 'file') == 2;
if full
    S   = load(cfgfile, 'cfg');
    cfg = S.cfg;
else
    warning('sf:redo', ['%s not found. Returning a reduced fp; cfg.peaks options ' ...
        'that you do not specify take their DEFAULT values, not those of the ' ...
        'original run (e.g. gridstep, smoothhz). Run sf_fingerprint once for ' ...
        'this subject to create the cfg file.'], cfgfile);
    cfg         = ident;
    cfg.cluster = clu.cfg;
end

% --- merge the changes
ignored = setdiff(fieldnames(cfgnew), {'dir','sub','peaks','save','verbose','keepspectra'});
if ~isempty(ignored)
    warning('sf:redo', ['Ignored in cfgnew (taken from the saved run): %s. ' ...
        'Only cfg.peaks can be changed here.'], strjoin(ignored', ', '));
end

cfg.sub             = cfgnew.sub;
cfg.dir.fingerprint = cfgnew.dir.fingerprint;
for d = {'spectra', 'nclust'}
    if isfield(cfgnew.dir, d{1}) && ~isempty(cfgnew.dir.(d{1}))
        cfg.dir.(d{1}) = cfgnew.dir.(d{1});
    end
end
if isfield(cfgnew, 'peaks') && isstruct(cfgnew.peaks)
    fn = fieldnames(cfgnew.peaks);
    for i = 1:numel(fn)
        cfg.peaks.(fn{i}) = cfgnew.peaks.(fn{i});
    end
end
cfg.save = '';                                   % never overwrite the original fp file
for fld = {'save', 'verbose', 'keepspectra'}
    if isfield(cfgnew, fld{1}), cfg.(fld{1}) = cfgnew.(fld{1}); end
end
cfg = sf_defaults(cfg);                          % validates the merged settings

% --- peaks
peaks = sf_peaks(cfg, clu);

% --- rebuild fp.spec (spectra + outlier flags)
spfile = '';
if full, spfile = sf_cachefile(cfg, 'spectra'); end
if ~isempty(spfile) && exist(spfile, 'file')
    S    = load(spfile, 'spec');
    spec = sf_flag_outliers(cfg, S.spec);
    if ~isequal(~spec.keep, isnan(clu.id))
        warning('sf:redo', ['Outlier flags of the spectra do not match the saved ' ...
            'clusters. Are the spectra and cluster files from the same run?']);
    end
else
    if full
        warning('sf:redo', 'Spectra file not found; fp.spec is reduced.');
    end
    spec = struct('freq', clu.freq, 'label', clu.label);
end
if strcmp(cfg.keepspectra, 'no') && isfield(spec, 'pow')
    spec = rmfield(spec, 'pow');
end

% --- rebuild fp.nclust (k used for the clusters, repetitions if cached)
nclust         = struct();
nclust.mode    = cfg.nclust.mode;
nclust.cfg     = cfg.nclust;
nclust.k       = clu.k;
nclust.select  = cfg.nclust.select;
nclust.allk    = [];
nclust.allsilh = [];
if strcmp(cfg.nclust.mode, 'fixed')
    nclust.select = 'fixed';
else
    nfile = '';
    if full, nfile = sf_cachefile(cfg, 'nclust'); end
    if ~isempty(nfile) && exist(nfile, 'file')
        N = load(nfile, 'allk', 'allsilh');
        nclust.allk    = N.allk;
        nclust.allsilh = N.allsilh;
    end
end

% --- same structure as SF_FINGERPRINT
fp        = struct();
fp.spec   = spec;
fp.nclust = nclust;
fp.clu    = clu;
fp.peaks  = peaks;
fp.freq   = clu.freq;
fp.label  = clu.label;
fp.cfg    = cfg;

if ~isempty(cfg.save)
    outdir = fileparts(cfg.save);
    if ~isempty(outdir) && ~exist(outdir, 'dir'), mkdir(outdir); end
    save(cfg.save, 'fp', '-v7.3');
    if cfg.verbose, fprintf('Fingerprint saved to %s\n', cfg.save); end
end

end
