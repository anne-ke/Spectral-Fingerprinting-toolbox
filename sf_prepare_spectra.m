function spec = sf_prepare_spectra(cfg, data)

% SF_PREPARE_SPECTRA cuts continuous FieldTrip data into (overlapping)
% segments, computes a multitaper power spectrum per segment and
% (optionally) normalises by the average spectrum.
%
% Use as
%   spec = sf_prepare_spectra(cfg, data)
% where data is a continuous FieldTrip raw data structure (as from
% ft_preprocessing) and cfg.spectra contains the options described in
% SF_DEFAULTS.
%
% Caching: if cfg.dir.spectra is set, the spectra are saved to
% <cfg.dir.spectra>/<cfg.sub>_spectra.mat and loaded again on the next
% run if the data and the cfg.spectra settings are unchanged.
% cfg.spectra.overwrite = true forces recomputation.
%
% Channels: cfg.spectra.chans can be numeric indices, channel labels, or
% FieldTrip channel groups such as {'EEG'} or {'all', '-EOG1'} (resolved
% with FT_CHANNELSELECTION).
%
% Output (struct)
%   spec.pow     = segments x channels x freqs (normalised if requested)
%   spec.freq    = frequency axis (strictly increasing)
%   spec.label   = labels of the channels that were used
%   spec.chansel = indices of those channels in the input data
%   spec.pp      = grand-average spectrum used for normalisation (1 x freqs)
%   spec.cfg     = the cfg.spectra that was used
%
% See also SF_DEFAULTS, SF_FLAG_OUTLIERS, SF_FINGERPRINT, SF_CACHEFILE

cfg   = sf_defaults(cfg);
c     = cfg.spectra;
cfile = sf_cachefile(cfg, 'spectra');

% --- try to load cached spectra
% signature of the input data (cheap checksums) and of the settings
dsig         = struct();
dsig.label   = data.label;
dsig.fsample = [];
if isfield(data, 'fsample'), dsig.fsample = data.fsample; end
dsig.ntrial  = numel(data.trial);
dsig.size    = size(data.trial{1});
s = 0; q = 0;
for it = 1:numel(data.trial)
    x = double(data.trial{it}(:));
    s = s + sum(x);
    q = q + sum(x.^2);
end
dsig.sum = s;
dsig.sq  = q;
sig = struct('data', dsig, 'spectra', rmfield(c, {'overwrite', 'normalise'}));

if ~isempty(cfile) && ~c.overwrite && exist(cfile, 'file')
    S = load(cfile);
    if isfield(S, 'sig') && sf_sigmatch(S.sig, sig)
        spec     = S.spec;
        spec.cfg = c;
        if cfg.verbose, fprintf('Spectra: loaded from %s\n', cfile); end
        return
    else
        warning('sf:cachemismatch', ...
            ['%s does not match the current data/settings and will be ' ...
             'recomputed and overwritten.'], cfile);
    end
end

% --- channel selection (indices, labels or FieldTrip channel groups)
if isempty(c.chans)
    chansel = 1:numel(data.label);
elseif iscellstr(c.chans) || isstring(c.chans) %#ok<ISCLSTR>
    sel = ft_channelselection(cellstr(c.chans), data.label);
    if isempty(sel)
        error('sf:chans', 'No channels found for cfg.spectra.chans.');
    end
    [~, chansel] = ismember(sel, data.label);
    chansel = chansel(:)';
else
    chansel = c.chans(:)';
end
labels = data.label(chansel);

% --- segmentation
cfg_seg         = [];
cfg_seg.length  = c.segsize;
cfg_seg.overlap = c.overlap;
data = ft_redefinetrial(cfg_seg, data);

% make time axes identical (prevents problems in ft_freqanalysis)
data.time = repmat(data.time(1), 1, numel(data.time));

% --- spectral analysis
% Note: FieldTrip may warn that output frequencies differ from the
% requested ones; foi is mapped onto the nearest FFT bins. This is expected.
cfg_f            = [];
cfg_f.method     = c.method;
cfg_f.output     = 'pow';
cfg_f.taper      = c.taper;
cfg_f.t_ftimwin  = c.t_ftimwin;
cfg_f.tapsmofrq  = c.tapsmofrq;
cfg_f.pad        = c.pad;
cfg_f.keeptrials = 'yes';
cfg_f.foi        = c.foi;
cfg_f.channel    = labels;

switch c.method
    case 'mtmfft'
        cfg_f.tapsmofrq = c.tapsmofrq;
    case 'mtmconvol'
        % % one window position per segment: the segment centre
        % tax = data.time{1};
        % cfg_f.toi       = mean(tax([1 end]));
        % multiple toi per segment
        tax  = data.time{1};
        half = max(cfg_f.t_ftimwin) / 2;                 % half the longest window
        cfg_f.toi = tax(1) + half + 0.05 : 0.25 : tax(end) - half - 0.05;
        % window never longer than the segment
        cfg_f.t_ftimwin = min(c.t_ftimwin, c.segsize);
        % (if the taper is 'dpss', also set cfg_f.tapsmofrq)
end
if ~cfg.verbose, cfg_f.feedback = 'no'; end
freq = ft_freqanalysis(cfg_f, data);

% mtmconvol returns rpt_chan_freq_time with a single time point
if strcmp(freq.dimord, 'rpt_chan_freq_time')
    freq.powspctrm = mean(freq.powspctrm, 4, 'omitnan');
    freq.dimord    = 'rpt_chan_freq';
end


if ~strcmp(freq.dimord, 'rpt_chan_freq')
    error('sf:dimord', ['Expected dimord rpt_chan_freq but got %s. ' ...
        'Is there more than one segment?'], freq.dimord);
end

% --- remove duplicate frequency bins (foi finer than FFT resolution)
[ff, iu] = unique(freq.freq(:)');
pow = freq.powspctrm(:, :, iu);
if numel(ff) < numel(freq.freq)
    warning('sf:dupfreq', ['%d duplicate frequency bins removed ' ...
        '(foi finer than the FFT resolution).'], numel(freq.freq) - numel(ff));
end


% --- remove frequencies for which the window did not fit in the segment
bad = squeeze(all(all(isnan(pow), 1), 2));
if any(bad)
    warning('sf:nanfreq', ['Removed %d frequencies without valid data ' ...
        '(window longer than segment): %s Hz'], nnz(bad), mat2str(ff(bad)));
    ff  = ff(~bad);
    pow = pow(:, :, ~bad);
end
if any(isnan(pow(:)))
    error('sf:nan', 'NaNs remain in the spectra after removing empty frequencies.');
end


% --- grand-average spectrum of ALL segments. Only used by SF_FLAG_OUTLIERS
% for its outlier measure; the actual normalisation happens afterwards in
% SF_NORMALISE_SPECTRA, on the clean segments only.
pp = reshape(mean(mean(pow, 1), 2), 1, []);

spec         = [];
spec.pow     = pow;
spec.freq    = ff;
spec.label   = labels(:);
spec.chansel = chansel;
spec.pp      = pp;
spec.normalised = false;
spec.cfg     = c;

if cfg.verbose
    fprintf('Spectra ready: %d segments x %d channels x %d frequencies\n', size(pow));
end

% --- save
if ~isempty(cfile)
    outdir = fileparts(cfile);
    if ~isempty(outdir) && ~exist(outdir, 'dir'), mkdir(outdir); end
    save(cfile, 'spec', 'sig', '-v7.3');
    if cfg.verbose, fprintf('Spectra: saved to %s\n', cfile); end
end

end
