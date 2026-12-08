%% Example script
% replace folders, goodsub etc. with your own info

%% fieldtrip and folders/info
clear all

% Make sure FieldTrip is on your path
addpath('c:\Users\AKeitel\OneDrive - University of Dundee\toolboxes\fieldtrip-20230606\');
ft_defaults;

% folders
DIR.project     = 'c:\Users\akeitel\OneDrive - University of Dundee\Carnegie\';
DIR.data        = [DIR.project 'data\clean\'];
DIR.results     = [DIR.project 'results_specsig\'];

% add path with spectral fingerprinting scripts
addpath('c:\Users\AKeitel\OneDrive - University of Dundee\01_projects\Spectral_Fingerprinting_toolbox\')

goodsub = [1:18 20:41];
nsub = length(goodsub);
condstr = {'Rest_EO','Rest_EC'};
ncond = length(condstr);


%% settings

cfg = [];

% --- where to save intermediate results ---------------------------------
% One folder per processing step and per analysis version. To try a
% different version (e.g. other segment length), change runname: everything
% is then recomputed and saved in new folders, the old version is untouched.
% To only try other peak settings, keep runname and change cfg.peaks.*
% (spectra, k and clusters are then loaded from the saved files).


runname = 'v1_seg4s_mtmfft_2t_40Hz';    % set meaningful folder name for this run

cfg.dir.spectra     = fullfile(DIR.results, 'spectra', runname);
cfg.dir.nclust      = fullfile(DIR.results, 'nclust', runname);
cfg.dir.fingerprint = fullfile(DIR.results, 'fingerprint', runname);

cfg.seed              = 1;      % reproducible results ([] = random)

% --- spectra --------------------------------------------------------------
cfg.spectra.segsize   = 4;
cfg.spectra.overlap   = 0.5;

% detail frequencies here, cannot be more than n of segments
foi = unique([1:.25:15 15:.5:20 20:45]);
cfg.spectra.foi         = foi;
cfg.spectra.pad         = 'nextpow2';
cfg.spectra.tapsmofrq   = 2;
cfg.spectra.chans       = {'EEG'};         % excludes face electrodes
cfg.spectra.taper       = 'dpss';       % overwrite 'dpss' default
cfg.spectra.method      = 'mtmfft';     % overwrite 'mtmfft' default
cfg.spectra.overwrite   = false;           % true = force recomputation


% --- outliers -------------------------------------------------------------
cfg.outliers.zcutoff  = 2.5;

% --- number of clusters ---------------------------------------------------
cfg.nclust.mode       = 'optimal';       % 'optimal' | 'fixed'
cfg.nclust.k          = 10;              % only used if 'fixed'
cfg.nclust.maxk       = 10;
cfg.nclust.niter      = 1000;
cfg.nclust.select     = 'silh';          % 'silh' | 'mode' | 'max'
cfg.nclust.overwrite  = false;           % true = force recomputation

% --- clustering -----------------------------------------------------------
cfg.cluster.regu      = 0.12;
cfg.cluster.overwrite = false;           % true = force recomputation

% --- peaks (fast, can be varied without redoing anything above) -----------
cfg.peaks.bands         = {'delta',[1 4]; 'theta',[4.1 8]; 'alpha',[8.1 13]; 'lowBeta',[13.1 20]; 'highBeta',[20.2 30]; 'gamma',[30.1 40]};
cfg.peaks.minprom       = 0.05;            % .05 accepts more clusters than .10
cfg.peaks.choose        = 'highamp';
cfg_redo.peaks.promref  = 'band';

%% sf - participant loop

icond = 1; % eyes open

for isub = goodsub

    fprintf('\n### Computing spectral fingerprint for participant %d\n',isub);
    cfg.sub             = isub;
    filename            = sprintf('clean_sub%d_%s',isub,condstr{icond});
    cfg.save            = fullfile(cfg.dir.fingerprint, sprintf('sub%d_fingerprint.mat',isub));

    filename            = sprintf('clean_sub%d_rest',isub);

    % read clean continuous Fieldtrip data
    load(sprintf('%s%s', DIR.data, filename),'data');

    % read clean continuous eeglab data
    % data = ft_preprocessing(sprintf('%s%s', DIR.data, filename));

    % cut out only the 7 mins we need
    cfg_cut = [];
    cfg_cut.toilim    = [0 420];    % 420 sec = 7 min
    data = ft_redefinetrial(cfg_cut,data);

    % run the whole pipeline (slow steps are loaded from disk if already saved)

    fp = sf_fingerprint(cfg, data);       

    disp(fp.peaks.table)
end


%% PEAKS ONLY: redo the peaks of a saved run with other peak settings
% Run this section on its own (no data loading, takes seconds). 
runname = 'v4_seg2s_fft_2t_40Hz';

for isub = goodsub

    cfg_redo = [];
    cfg_redo.dir.fingerprint    = fullfile(DIR.results, 'fingerprint', runname);
    cfg_redo.sub                = isub;
    cfg_redo.save               = fullfile(cfg_redo.dir.fingerprint, sprintf('sub%d_fingerprint2.mat', isub));
    
    cfg_redo.peaks.minprom      = 0.05;      % only list what changes
    cfg_redo.peaks.promref      = 'band';
    cfg_redo.peaks.smoothhz     = 2;
    cfg_redo.peaks.choose       = 'highamp';

    fp = sf_fingerprint_redo_peaks(cfg_redo);
    % disp(fp.peaks.table)
    % disp(array2table(fp.peaks.count, 'VariableNames', fp.peaks.bands, 'RowNames', fp.peaks.label))

end