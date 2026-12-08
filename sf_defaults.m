function cfg = sf_defaults(cfg)

% SF_DEFAULTS fills in every missing cfg field with its default value and
% validates the choices. This is the single place where defaults live.
% It is idempotent (running it twice changes nothing), so every sf_*
% function calls it on entry and can be used stand-alone.
%
% Use as
%   cfg = sf_defaults(cfg)
%
% TOP LEVEL
%   cfg.sub             = file name stem, e.g. 'sub01' (required if any cfg.dir is set)
%   cfg.dir.spectra     = folder for the segment spectra ('' = do not save)
%   cfg.dir.nclust      = folder for the optimal-k results ('' = do not save)
%   cfg.dir.fingerprint = folder for the clustered spectra ('' = do not save)
%                         Use different folders for different analysis versions.
%                         Files: <name>_spectra.mat, <name>_nclust.mat,
%                         <name>_clusters.mat (see SF_CACHEFILE)
%   cfg.save            = file name for the final output .mat ('' = do not save)
%   cfg.keepspectra     = 'yes' or 'no', keep segment spectra in output (default 'yes')
%   cfg.seed            = integer for reproducible clustering ([] = random)
%   cfg.verbose         = true or false
%
% SPECTRA (sf_prepare_spectra)
%   cfg.spectra.segsize    = segment length in s (3)
%   cfg.spectra.overlap    = overlap between segments, 0..1 (0.5)
%   cfg.spectra.foi        = frequencies of interest (semi-log grid, 0.25-120 Hz)
%   cfg.spectra.tapsmofrq  = multitaper smoothing in Hz (2)
%   cfg.spectra.taper      = 'dpss'
%   cfg.spectra.pad        = 'nextpow2'
%   cfg.spectra.chans      = channel indices, or labels / FieldTrip channel
%                            groups such as {'EEG'} ([] = all)
%   cfg.spectra.normalise  = 'ratio' (divide by grand-average spectrum) or 'none'
%   cfg.spectra.overwrite  = true forces recomputing and overwriting (false)
%
% OUTLIERS (sf_flag_outliers)
%   cfg.outliers.zcutoff   = z-score cutoff on mean segment power (1.5)
%   cfg.outliers.tail      = 'upper' (high power only), 'both' or 'none'
%
% NUMBER OF CLUSTERS (sf_nclusters)
%   cfg.nclust.mode        = 'optimal' (silhouette + k-means) or 'fixed'
%   cfg.nclust.k           = number of clusters if 'fixed' (10)
%   cfg.nclust.mink        = smallest k tested (1)
%   cfg.nclust.maxk        = largest k tested (10)
%   cfg.nclust.niter       = repetitions of the k-means/silhouette search (1000)
%   cfg.nclust.select      = how to pick k from the repetitions:
%                            'silh' (k of the best silhouette), 'mode', 'max'.
%                            Not part of the cache check: change it freely and
%                            k is re-picked from the cached repetitions.
%   cfg.nclust.distance    = 'cosine'
%   cfg.nclust.parallel    = true or false (parfor if Parallel Toolbox exists)
%   cfg.nclust.overwrite   = true forces recomputing and overwriting (false)
%
% CLUSTERING (sf_cluster)
%   cfg.cluster.regu       = GMM regularisation value (0.12)
%   cfg.cluster.replicates = k-means replicates used to initialise GMM (10)
%   cfg.cluster.distance   = 'cosine'
%   cfg.cluster.covtype    = GMM covariance type, 'full' or 'diagonal'
%   cfg.cluster.overwrite  = true forces recomputing and overwriting (false)
%
% PEAKS (sf_peaks)
%   cfg.peaks.bands        = Nx2 cell {name, [lo hi]}; bands are [lo hi),
%                            the highest upper edge is inclusive
%   cfg.peaks.source       = which cluster spectra to use: 'gmm' (GMM means,
%                            default) or 'km' (plain cluster means)
%   cfg.peaks.minprom      = min prominence as fraction of cluster max (0.05)
%   cfg.peaks.minheight    = min peak height (0)
%   cfg.peaks.smoothhz     = Savitzky-Golay window width in Hz (2; 0 = off)
%   cfg.peaks.sgorder      = Savitzky-Golay polynomial order (3)
%   cfg.peaks.gridstep     = uniform grid step in Hz used for smoothing (0.25)
%   cfg.peaks.fallback     = 'none' or 'max' (use cluster maximum if no peak found)
%   cfg.peaks.choose       = 'highamp' (default, per channel and band the peak with the 
%                             largest height), 'all' (every peak),  or
%                            'longest' (the peak of the cluster that contains the
%                            most segments, i.e. largest pt)
%
% See also SF_FINGERPRINT, SF_CACHEFILE

if nargin < 1 || isempty(cfg)
    cfg = struct();
end

% top level
cfg.sub        = ft_getopt(cfg, 'sub', '');
cfg.save        = ft_getopt(cfg, 'save', '');
cfg.keepspectra = ft_getopt(cfg, 'keepspectra', 'yes');
cfg.seed        = ft_getopt(cfg, 'seed', []);
cfg.verbose     = ft_getopt(cfg, 'verbose', true);

% folders for intermediate results
d = getsub(cfg, 'dir');
d.spectra     = ft_getopt(d, 'spectra', '');
d.nclust      = ft_getopt(d, 'nclust', '');
d.fingerprint = ft_getopt(d, 'fingerprint', '');
cfg.dir = d;

% spectra
s = getsub(cfg, 'spectra');
s.method    = ft_getopt(s, 'method', 'mtmfft');
s.segsize   = ft_getopt(s, 'segsize', 3);
s.overlap   = ft_getopt(s, 'overlap', 0.5);
s.foi       = ft_getopt(s, 'foi', unique([.25:.25:15 15:.5:20 20:40 40:2:60 60:5:120]));
s.t_ftimwin = ft_getopt(s, 't_ftimwin', 3./s.foi); % 3 cycles per frequency
s.tapsmofrq = ft_getopt(s, 'tapsmofrq', 2);
s.taper     = ft_getopt(s, 'taper', 'dpss');
s.pad       = ft_getopt(s, 'pad', 'nextpow2');
s.chans     = ft_getopt(s, 'chans', []);
s.normalise = validatestring(ft_getopt(s, 'normalise', 'ratio'), {'ratio','none'});
s.overwrite = ft_getopt(s, 'overwrite', false);
cfg.spectra = s;

% outliers
o = getsub(cfg, 'outliers');
o.zcutoff = ft_getopt(o, 'zcutoff', 1.5);
o.tail    = validatestring(ft_getopt(o, 'tail', 'upper'), {'upper','both','none'});
cfg.outliers = o;

% number of clusters
n = getsub(cfg, 'nclust');
n.mode      = validatestring(ft_getopt(n, 'mode', 'optimal'), {'optimal','fixed'});
n.k         = ft_getopt(n, 'k', 10);
n.mink      = ft_getopt(n, 'mink', 1);
n.maxk      = ft_getopt(n, 'maxk', 10);
n.niter     = ft_getopt(n, 'niter', 1000);
n.select    = validatestring(ft_getopt(n, 'select', 'silh'), {'silh','mode','max'});
n.distance  = ft_getopt(n, 'distance', 'cosine');
n.parallel  = ft_getopt(n, 'parallel', true);
n.overwrite = ft_getopt(n, 'overwrite', false);
cfg.nclust = n;

% clustering
c = getsub(cfg, 'cluster');
c.regu       = ft_getopt(c, 'regu', 0.12);
c.replicates = ft_getopt(c, 'replicates', 10);
c.distance   = ft_getopt(c, 'distance', 'cosine');
c.covtype    = validatestring(ft_getopt(c, 'covtype', 'full'), {'full','diagonal'});
c.overwrite  = ft_getopt(c, 'overwrite', false);
cfg.cluster = c;

% peaks
p = getsub(cfg, 'peaks');
p.bands = ft_getopt(p, 'bands', {'delta',[1 4]; 'theta',[4 8]; 'alpha',[8 13]; ...
                                 'beta1',[13 20]; 'beta2',[20 30]; 'gamma',[30 120]});
if ~iscell(p.bands) || size(p.bands, 2) ~= 2
    error('sf:bands', 'cfg.peaks.bands must be an Nx2 cell array {name, [lo hi]}.');
end
p.source    = validatestring(ft_getopt(p, 'source', 'gmm'), {'gmm','km'});
p.minprom   = ft_getopt(p, 'minprom', 0.05);
p.promref    = validatestring(ft_getopt(p, 'promref', 'band'), {'max','inband','band'});
p.minpromabs = ft_getopt(p, 'minpromabs', 0);   % absolute floor, same units as the spectrum
p.minheight = ft_getopt(p, 'minheight', 0);
p.smoothhz  = ft_getopt(p, 'smoothhz', 2);
p.sgorder   = ft_getopt(p, 'sgorder', 3);
p.gridstep  = ft_getopt(p, 'gridstep', 0.25);
p.fallback  = validatestring(ft_getopt(p, 'fallback', 'none'), {'none','max'});
p.choose = validatestring(ft_getopt(p, 'choose', 'highamp'), {'all','highamp','longest'});

cfg.peaks = p;

end

function s = getsub(cfg, name)
if isfield(cfg, name) && isstruct(cfg.(name))
    s = cfg.(name);
else
    s = struct();
end
end
