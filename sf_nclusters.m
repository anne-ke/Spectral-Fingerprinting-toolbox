function nclust = sf_nclusters(cfg, spec)

% SF_NCLUSTERS determines the number of clusters per channel, either fixed
% (cfg.nclust.mode = 'fixed') or by repeated k-means + silhouette
% evaluation (cfg.nclust.mode = 'optimal').
%
% Use as
%   nclust = sf_nclusters(cfg, spec)
% where spec comes from SF_PREPARE_SPECTRA and SF_FLAG_OUTLIERS.
%
% Caching: if cfg.dir.nclust is set, the slow k-means/silhouette
% repetitions (allk, allsilh) are saved to
% <cfg.dir.nclust>/<cfg.name>_nclust.mat. On the next run the file is
% loaded instead of recomputed, provided it was made from the same data
% (incl. outlier removal) and the same mink, maxk, niter, distance and
% seed. cfg.nclust.select is not part of that check: allk/allsilh are
% cached, so you can change 'silh'/'mode'/'max' and re-pick k instantly.
% cfg.nclust.overwrite = true forces a recomputation.
%
% Output (struct)
%   nclust.k       = 1 x channels, chosen number of clusters
%   nclust.mode    = 'optimal' or 'fixed'
%   nclust.select  = selection rule used ('silh', 'mode', 'max' or 'fixed')
%   nclust.allk    = channels x niter, optimal k of each repetition
%   nclust.allsilh = channels x niter, silhouette value of each repetition
%   nclust.cfg     = the cfg.nclust that was used
%
% Note: cfg.nclust.mink = 1 mirrors the original analysis. If evalclusters
% complains about k = 1 for the silhouette criterion, set mink = 2.
%
% Reproducibility: if cfg.seed is set, every repetition is seeded
% deterministically, also when running in parallel.
%
% See also SF_DEFAULTS, SF_CLUSTER, SF_CACHEFILE, SF_DATASIG, SF_SIGMATCH

cfg   = sf_defaults(cfg);
c     = cfg.nclust;
cfile = sf_cachefile(cfg, 'nclust');
nchan = size(spec.pow, 2);

nclust        = struct();
nclust.mode   = c.mode;
nclust.cfg    = c;

if strcmp(c.mode, 'fixed')
    nclust.k       = repmat(c.k, 1, nchan);
    nclust.select  = 'fixed';
    nclust.allk    = [];
    nclust.allsilh = [];
    return
end

% --- try to load cached repetitions
sig = struct('data', sf_datasig(spec), 'mink', c.mink, 'maxk', c.maxk, ...
    'niter', c.niter, 'distance', c.distance, 'seed', cfg.seed);

allk    = [];
allsilh = [];
if ~isempty(cfile) && ~c.overwrite && exist(cfile, 'file')
    S = load(cfile);
    if isfield(S, 'sig') && sf_sigmatch(S.sig, sig)
        allk    = S.allk;
        allsilh = S.allsilh;
        if cfg.verbose, fprintf('Optimal k: loaded from %s\n', cfile); end
    else
        warning('sf:cachemismatch', ...
            ['%s does not match the current data/settings and will be ' ...
             'recomputed and overwritten.'], cfile);
    end
end

% --- otherwise compute
if isempty(allk)
    allk    = NaN(nchan, c.niter);
    allsilh = NaN(nchan, c.niter);

    % local copies for parfor
    seed     = cfg.seed;
    distance = c.distance;
    niter    = c.niter;
    nworkers = Inf;
    if ~c.parallel, nworkers = 0; end   % parfor (..., 0) runs serially

    tic
    if cfg.verbose, ft_progress('init', 'text', 'Optimal k'); end
    for ichan = 1:nchan
        if cfg.verbose
            ft_progress(ichan/nchan, 'Optimal k: channel %d/%d', ichan, nchan);
        end
        X     = sf_chan_data(spec, ichan);
        kmax  = min(c.maxk, size(X, 1) - 1);   % cannot test more clusters than segments
        klist = c.mink:kmax;

        k_it    = NaN(1, niter);
        silh_it = NaN(1, niter);
        parfor (it = 1:niter, nworkers)
            if ~isempty(seed)
                rng(seed + 1000*ichan + it);
            end
            E = evalclusters(X, 'kmeans', 'silhouette', 'KList', klist, 'Distance', distance);
            k_it(it)    = E.OptimalK;
            silh_it(it) = E.CriterionValues(E.InspectedK == E.OptimalK);
        end
        allk(ichan, :)    = k_it;
        allsilh(ichan, :) = silh_it;
    end
    if cfg.verbose, ft_progress('close'); end
    if cfg.verbose, fprintf('Optimal cluster numbers done in %.1f s\n', toc); end
    
    if ~isempty(cfile)
        outdir = fileparts(cfile);
        if ~isempty(outdir) && ~exist(outdir, 'dir'), mkdir(outdir); end
        save(cfile, 'allk', 'allsilh', 'sig', '-v7');
        if cfg.verbose, fprintf('Optimal k: saved to %s\n', cfile); end
    end
end

% --- pick k from the repetitions (not part of the cache check)
switch c.select
    case 'silh'
        [~, imax] = max(allsilh, [], 2);
        k = allk(sub2ind(size(allk), (1:nchan)', imax))';
    case 'mode'
        k = mode(allk, 2)';
    case 'max'
        k = max(allk, [], 2)';
end

nclust.k       = k;
nclust.select  = c.select;
nclust.allk    = allk;
nclust.allsilh = allsilh;

end
