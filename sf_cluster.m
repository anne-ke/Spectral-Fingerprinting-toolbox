function clu = sf_cluster(cfg, spec, nclust)

% SF_CLUSTER clusters the segment spectra of every channel: k-means
% (cosine distance) initialises a Gaussian mixture model whose component
% means are the spectral fingerprint clusters.
%
% Use as
%   clu = sf_cluster(cfg, spec, nclust)
%
% Caching: if cfg.dir.fingerprint is set, the result is saved to
% <cfg.dir.fingerprint>/<cfg.name>_clusters.mat. On the next run it is
% loaded instead of recomputed, provided it was made from the same data,
% the same number of clusters per channel, the same cfg.cluster settings
% and the same seed. cfg.peaks options are not part of this check, so
% peak extraction can be tried out freely. cfg.cluster.overwrite = true
% forces a recomputation.
%
% Output (struct)
%   clu.gmm   = maxk x freqs x channels, GMM cluster spectra (NaN-padded)
%   clu.km    = maxk x freqs x channels, plain k-means-style cluster means
%   clu.id    = segments x channels, cluster of each segment
%               (NaN = segment was removed as an outlier)
%   clu.pt    = maxk x channels, % of (kept) segments in each cluster
%   clu.k     = 1 x channels, number of clusters
%   clu.freq  = frequency axis
%   clu.label = channel labels
%   clu.cfg   = the cfg.cluster that was used
%
% See also SF_DEFAULTS, SF_NCLUSTERS, SF_PEAKS, SF_CACHEFILE

cfg   = sf_defaults(cfg);
c     = cfg.cluster;
cfile = sf_cachefile(cfg, 'fingerprint');

[nseg, nchan, nfreq] = size(spec.pow);
k    = nclust.k;
kmax = max(k);

% --- try to load cached clusters
sig = struct('data', sf_datasig(spec), 'k', k, ...
    'cluster', rmfield(c, 'overwrite'), 'seed', cfg.seed);

if ~isempty(cfile) && ~c.overwrite && exist(cfile, 'file')
    S = load(cfile);
    if isfield(S, 'sig') && sf_sigmatch(S.sig, sig)
        clu     = S.clu;
        clu.cfg = c;
        if cfg.verbose, fprintf('Clustering: loaded from %s\n', cfile); end
        return
    else
        warning('sf:cachemismatch', ...
            ['%s does not match the current data/settings and will be ' ...
             'recomputed and overwritten.'], cfile);
    end
end

% --- compute
if ~isempty(cfg.seed)
    rng(cfg.seed);
end

gmm = NaN(kmax, nfreq, nchan);
km  = NaN(kmax, nfreq, nchan);
pt  = NaN(kmax, nchan);
id  = NaN(nseg, nchan);

if cfg.verbose, ft_progress('init', 'text', 'Clustering'); end
for ichan = 1:nchan
    if cfg.verbose
        ft_progress(ichan/nchan, 'Clustering: channel %d/%d (k = %d)', ichan, nchan, k(ichan));
    end

    [X, keep] = sf_chan_data(spec, ichan);
    kk = k(ichan);

    idd = kmeans(X, kk, 'Distance', c.distance, 'Replicates', c.replicates, ...
        'EmptyAction', 'singleton');
    gm  = fitgmdist(X, kk, 'Start', idd, 'RegularizationValue', c.regu, ...
        'CovarianceType', c.covtype);
    lab = cluster(gm, X);

    gmm(1:kk, :, ichan) = gm.mu;
    id(keep, ichan)     = lab;

    for ik = 1:kk
        sel = lab == ik;
        km(ik, :, ichan) = mean(X(sel, :), 1);   % NaN if a cluster is empty
        pt(ik, ichan)    = 100 * mean(sel);
    end
end
if cfg.verbose, ft_progress('close'); end

clu       = struct();
clu.gmm   = gmm;
clu.km    = km;
clu.id    = id;
clu.pt    = pt;
clu.k     = k;
clu.freq  = spec.freq;
clu.label = spec.label;
clu.cfg   = c;

% --- save
if ~isempty(cfile)
    outdir = fileparts(cfile);
    if ~isempty(outdir) && ~exist(outdir, 'dir'), mkdir(outdir); end
    save(cfile, 'clu', 'sig', '-v7');
    if cfg.verbose, fprintf('Clustering: saved to %s\n', cfile); end
end

end
