function peaks = sf_peaks(cfg, clu)

% SF_PEAKS finds spectral peaks in the cluster spectra of every channel and
% assigns them to frequency bands. This step is fast and has no random
% component, so cfg.peaks can be varied freely on a saved clustering
% result without redoing the spectra, number-of-clusters or clustering steps.
%
% Use as
%   peaks = sf_peaks(cfg, clu)
% where clu comes from SF_CLUSTER (or was loaded from its cache file).
%
% Method, for every cluster spectrum:
%   1. interpolate onto a uniform grid (cfg.peaks.gridstep)
%   2. smooth with a Savitzky-Golay filter (cfg.peaks.smoothhz, sgorder)
%   3. find local maxima with a minimum prominence of cfg.peaks.minprom *
%      the maximum of the smoothed spectrum, and a minimum height of
%      cfg.peaks.minheight
%   4. keep peaks that fall inside one of cfg.peaks.bands
%   5. if no peak is left and cfg.peaks.fallback = 'max', use the maximum
%      of the smoothed spectrum inside the bands instead
%   6. if cfg.peaks.choose is not 'all', keep only one peak per channel
%      and band:
%        'all'     = keep every peak
%        'highamp' = the peak with the largest height
%        'longest' = the peak of the cluster with the largest pt (% of
%                    segments); if that cluster has several peaks in the
%                    band, the highest of them. Ties in pt are resolved
%                    by height.
%
% Requires the Signal Processing Toolbox (findpeaks, and sgolayfilt if
% smoothing is on).
%
% Output (struct)
%   peaks.table    = table with one row per peak and the variables
%                    chan, label, cluster, band, freq, height, prominence,
%                    pt (% of segments in that cluster), fallback (true if
%                    the peak is a fallback maximum, prominence is NaN then),
%                    nfound (number of peaks that were found in this channel
%                    and band before choosing)
%   peaks.count    = channels x bands, number of peaks per band (after choosing)
%   peaks.countall = channels x bands, number of peaks per band before choosing
%   peaks.bands    = band names (nbands x 1 cell)
%   peaks.edges    = nbands x 2, band edges
%   peaks.label    = channel labels
%   peaks.grid     = uniform frequency grid used for smoothing
%   peaks.smooth   = maxk x grid x channels, smoothed cluster spectra
%   peaks.cfg      = the cfg.peaks that was used
%
% See also SF_DEFAULTS, SF_CLUSTER, SF_ASSIGN_BAND

cfg = sf_defaults(cfg);
p   = cfg.peaks;

if exist('findpeaks', 'file') == 0
    error('sf:toolbox', 'sf_peaks needs findpeaks from the Signal Processing Toolbox.');
end
if p.smoothhz > 0 && exist('sgolayfilt', 'file') == 0
    error('sf:toolbox', ['sf_peaks needs sgolayfilt from the Signal Processing ' ...
        'Toolbox (or set cfg.peaks.smoothhz = 0).']);
end

% --- bands
names = p.bands(:, 1);
edges = cell2mat(p.bands(:, 2));    % nbands x 2
nb    = size(edges, 1);

% --- cluster spectra to use
switch p.source
    case 'gmm'
        S = clu.gmm;
    case 'km'
        S = clu.km;
end
[kmax, ~, nchan] = size(S);
f   = clu.freq(:)';
lab = clu.label(:);

% --- uniform grid and Savitzky-Golay frame length (odd, > order)
fg = f(1):p.gridstep:f(end);
fl = 0;
if p.smoothhz > 0
    fl = round(p.smoothhz / p.gridstep);
    fl = max(fl, p.sgorder + 1);
    if mod(fl, 2) == 0, fl = fl + 1; end
    if fl > numel(fg)
        fl = numel(fg) - 1 + mod(numel(fg), 2);   % largest odd length that fits
    end
end
p.framelength = fl;

% ingrid = sf_assign_band(fg, edges) > 0;   % grid points inside any band
gridband = sf_assign_band(fg, edges);     % band index of every grid point
ingrid   = gridband > 0;

% --- find peaks
sm = NaN(kmax, numel(fg), nchan);

r_chan = zeros(0, 1);
r_clu  = zeros(0, 1);
r_bidx = zeros(0, 1);
r_name = cell(0, 1);
r_freq = zeros(0, 1);
r_h    = zeros(0, 1);
r_prom = zeros(0, 1);
r_pt   = zeros(0, 1);
r_fb   = false(0, 1);

for ichan = 1:nchan
    for ik = 1:clu.k(ichan)
        y = S(ik, :, ichan);
        if all(isnan(y)), continue; end   % empty cluster

        yg = interp1(f, y, fg, 'pchip');
        if p.smoothhz > 0
            yg = sgolayfilt(yg, p.sgorder, fl);
        end
        sm(ik, :, ichan) = yg;

        % candidate peaks: no prominence filter here, it is applied per reference below
        [pk, loc, ~, prom] = findpeaks(yg, fg, ...
            'MinPeakProminence', 0, 'MinPeakHeight', p.minheight);
        pk = pk(:); loc = loc(:); prom = prom(:);

        bidx = sf_assign_band(loc, edges);
        inb  = bidx > 0;
        pk = pk(inb); loc = loc(inb); prom = prom(inb); bidx = bidx(inb);

        % reference level for the prominence criterion
        switch p.promref
            case 'max'
                ref = max(yg) * ones(size(pk));
            case 'inband'
                ref = max(yg(ingrid)) * ones(size(pk));
            case 'band'
                bmax = arrayfun(@(b) max(yg(gridband == b)), 1:nb);
                ref  = bmax(bidx)';
        end
        ok = prom >= max(p.minprom * ref, p.minpromabs);
        pk = pk(ok); loc = loc(ok); prom = prom(ok); bidx = bidx(ok);
        fb = false(size(pk));

        if isempty(pk) && strcmp(p.fallback, 'max') && any(ingrid)
            idx      = find(ingrid);
            [h, im]  = max(yg(idx));
            pk       = h;
            loc      = fg(idx(im));
            prom     = NaN;
            bidx     = sf_assign_band(loc, edges);
            fb       = true;
        end

        n = numel(pk);
        if n == 0, continue; end
        r_chan(end+1:end+n, 1) = ichan;
        r_clu(end+1:end+n, 1)  = ik;
        r_bidx(end+1:end+n, 1) = bidx;
        r_name(end+1:end+n, 1) = names(bidx);
        r_freq(end+1:end+n, 1) = loc;
        r_h(end+1:end+n, 1)    = pk;
        r_prom(end+1:end+n, 1) = prom;
        r_pt(end+1:end+n, 1)   = clu.pt(ik, ichan);
        r_fb(end+1:end+n, 1)   = fb;
    end
end

% --- number of peaks per channel and band before choosing
countall = zeros(nchan, nb);
for i = 1:numel(r_chan)
    countall(r_chan(i), r_bidx(i)) = countall(r_chan(i), r_bidx(i)) + 1;
end
r_nfound = countall(sub2ind(size(countall), r_chan, r_bidx));

% --- choose one peak per channel and band
keep = true(numel(r_chan), 1);
if ~strcmp(p.choose, 'all')
    for ichan = 1:nchan
        for ib = 1:nb
            idx = find(r_chan == ichan & r_bidx == ib);
            if numel(idx) < 2, continue; end
            switch p.choose
                case 'highamp'
                    [~, m] = max(r_h(idx));
                    sel    = idx(m);
                case 'longest'
                    cand   = idx(r_pt(idx) == max(r_pt(idx)));
                    [~, m] = max(r_h(cand));    % tie-break / several peaks in one cluster
                    sel    = cand(m);
            end
            keep(idx) = false;
            keep(sel) = true;
        end
    end
end

r_chan = r_chan(keep);   r_clu = r_clu(keep);   r_bidx = r_bidx(keep);
r_name = r_name(keep);   r_freq = r_freq(keep); r_h = r_h(keep);
r_prom = r_prom(keep);   r_pt = r_pt(keep);     r_fb = r_fb(keep);
r_nfound = r_nfound(keep);

count = zeros(nchan, nb);
for i = 1:numel(r_chan)
    count(r_chan(i), r_bidx(i)) = count(r_chan(i), r_bidx(i)) + 1;
end

T = table(r_chan, lab(r_chan), r_clu, r_name, r_freq, r_h, r_prom, r_pt, r_fb, r_nfound, ...
    'VariableNames', {'chan', 'label', 'cluster', 'band', 'freq', 'height', ...
                      'prominence', 'pt', 'fallback', 'nfound'});

peaks          = struct();
peaks.table    = T;
peaks.count    = count;
peaks.countall = countall;
peaks.bands    = names;
peaks.edges    = edges;
peaks.label    = lab;
peaks.grid     = fg;
peaks.smooth   = sm;
peaks.cfg      = p;

if cfg.verbose
    fprintf('Peaks: %d peaks kept (%d found) in %d channels (choose = %s, minprom = %g, smoothhz = %g)\n', ...
        height(T), sum(countall(:)), nchan, p.choose, p.minprom, p.smoothhz);
end

end
