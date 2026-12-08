Spectral Fingerprinting (SF) Toolbox 
=============================================

CONTENTS
--------
1. WHAT IT DOES
2. REQUIREMENTS AND INSTALLATION
3. QUICK START
4. THE PIPELINE STEP BY STEP
5. SAVING AND RE-USING INTERMEDIATE RESULTS (CACHES)
6. ALL CFG OPTIONS (default in brackets)
7. REDOING THE PEAKS OF A SAVED RUN
8. OUTPUT STRUCTURES
9. TYPICAL USE CASES
10. CHOOSING AND CHECKING SETTINGS
11. USING THE PEAKS AT GROUP LEVEL (OPTIONAL)
12. TROUBLESHOOTING
13. FILE OVERVIEW
14. CHANGES IN THIS VERSION OF THE MANUAL


1. WHAT IT DOES
===============

Spectral fingerprinting describes the oscillatory activity of every EEG
channel by a small set of characteristic power spectra instead of one average
spectrum. Averaging a whole recording can hide a peak that is only present in
part of the time. If the spectra of short data segments are grouped first, a
peak that only occurs in some segments still shows up in the spectrum of its
own cluster.

The toolbox takes clean, continuous EEG data (a FieldTrip raw data structure)
and, for every channel:

  - cuts the data into overlapping segments and computes a multitaper power
    spectrum per segment,
  - removes segments with unusually high power (noise),
  - normalises the spectra by the grand-average spectrum of the remaining,
    clean segments,
  - finds the optimal number of spectral clusters (repeated k-means +
    silhouette criterion),
  - clusters the segment spectra (k-means initialises a Gaussian mixture
    model; the mixture means are the "spectral fingerprint" clusters),
  - finds spectral peaks in each cluster spectrum and assigns them to
    frequency bands.

The slow steps (spectra, number of clusters, clustering) are saved to disk and
re-used when data and settings are unchanged. Peak extraction is fast and has
no random component, so peak settings can be tried out freely. This can even
be done on a saved run without the original data (see section 7,
sf_fingerprint_redo_peaks).

Everything is controlled through one cfg structure. All options and their
defaults are listed in section 6 and live in a single file, sf_defaults.m.

If you use the toolbox, please cite: Keitel, A., & Gross, J. (2016).
Individual human brain areas can be identified from their characteristic
spectral activation fingerprints. PLoS biology, 14(6), e1002498.
https://doi.org/10.1371/journal.pbio.1002498


2. REQUIREMENTS AND INSTALLATION
================================

  - MATLAB
  - FieldTrip (on the path, ft_defaults run). The toolbox uses
    ft_redefinetrial, ft_freqanalysis, ft_channelselection, ft_getopt and
    ft_progress.
  - Statistics and Machine Learning Toolbox (kmeans, fitgmdist, evalclusters)
  - Signal Processing Toolbox (findpeaks, sgolayfilt) - needed by sf_peaks
  - Parallel Computing Toolbox - optional, speeds up the optimal-k search

Put all sf_*.m files in one folder and add it to the MATLAB path. If you
replace the files with a newer version, make sure no older copy is earlier on
the path (check with which sf_prepare_spectra -all).

Input data. A continuous FieldTrip raw data structure (one trial), for example
from ft_preprocessing or loaded from a .mat file. The data should already be
clean (filtered, re-referenced, artefacts and bad channels dealt with). The
toolbox only removes noisy segments, it does not clean the recording. Cut the
data to the length you want to analyse before calling the toolbox
(ft_redefinetrial with cfg.toilim). The number of segments per channel is
roughly (T - segsize) / (segsize x (1 - overlap)) + 1, so 7 minutes of data
with 2 s segments and 50% overlap give 419 segments.


3. QUICK START
==============

See sf_main.m for a complete example. In short:

    addpath('<fieldtrip folder>');  ft_defaults;
    addpath('<folder with the sf_*.m files>');

    cfg = [];
    cfg.sub             = 1;           % participant number (used in file names)
    cfg.dir.spectra     = 'D:\results\v1\spectra';
    cfg.dir.nclust      = 'D:\results\v1\nclust';
    cfg.dir.fingerprint = 'D:\results\v1\fingerprint';
    cfg.save            = 'D:\results\v1\fingerprint\sub1_fingerprint.mat';
    cfg.seed            = 1;           % reproducible clustering

    cfg.spectra.segsize   = 2;         % example values, see section 10
    cfg.spectra.foi       = unique([1:.25:15 15:.5:20 20:45]);
    cfg.spectra.pad       = 4;         % 4 s padding = 0.25 Hz frequency bins
    cfg.spectra.tapsmofrq = 2;
    cfg.spectra.chans     = {'EEG'};

    data = ft_preprocessing('mydata.set');   % clean, continuous data
    fp   = sf_fingerprint(cfg, data);
    disp(fp.peaks.table)

The first run takes a while (the optimal-k search is the slow part). The
intermediate results are saved in the three cfg.dir folders and the final
result in cfg.save. Running the same code again, with the same data and
settings, loads the saved files and takes seconds.

IMPORTANT: use a separate variable name (e.g. cfg_cut) for any other FieldTrip
call you make in between (cutting data etc.). Re-using "cfg" overwrites your
settings.

cfg.sub is the participant number (or label) that is used to build the file
names. Numbers are converted with num2str, so cfg.sub = 1 gives
sub1_spectra.mat and cfg.sub = '01' gives sub01_spectra.mat. Do not include
the letters "sub" yourself, or the file names become "subsub01_...".


4. THE PIPELINE STEP BY STEP
============================

sf_fingerprint runs the six functions below in this order. Each can also be
used stand-alone (see the note at the end of this section).

1. spec = sf_prepare_spectra(cfg, data)
---------------------------------------

Selects the channels (cfg.spectra.chans), cuts the data into overlapping
segments (segsize, overlap) and computes a multitaper power spectrum per
segment with ft_freqanalysis (default: method mtmfft, dpss tapers). The
requested frequencies (foi) are mapped onto the nearest FFT bins. Duplicate
bins are removed (with a warning), and frequencies for which no valid data
exist are dropped.

The spectra are stored as raw power. The normalisation is deliberately not
done here but in step 3, because it should be based on clean segments only.
The function does compute the grand-average spectrum of all segments
(spec.pp). Step 2 uses it as a provisional reference, nothing else.

Cached in cfg.dir.spectra.

2. spec = sf_flag_outliers(cfg, spec)
-------------------------------------

For every channel, the mean power across frequencies is computed per segment
and converted to a z-score across the segments of that channel. Segments with
z above cfg.outliers.zcutoff (tail 'upper'), or with |z| above it (tail
'both'), are flagged. Tail 'none' keeps all segments.

So that the overall shape of the spectrum does not dominate this measure, the
spectra are provisionally divided by the all-segment spectrum (only if
normalise = 'ratio') before the mean is taken. Note that the mean is taken
over the frequency bins in foi, so ranges with a denser frequency grid weigh
more.

Result: spec.keep (segments x channels, true = segment is used) and
spec.nremoved (segments removed per channel). The flags are stored once, so
the cluster assignments can always be mapped back to the original segments.

3. spec = sf_normalise_spectra(cfg, spec)
-----------------------------------------

If cfg.spectra.normalise = 'ratio', every spectrum is divided by the
grand-average spectrum (mean over segments and channels) calculated over the
KEPT segments only. spec.pp is replaced by this clean-data spectrum. With
'none' the spectra stay as they are.

After the ratio normalisation a value of 1 means "average power at that
frequency", so the peaks and dips of a cluster spectrum are relative to the
grand average. Calculating the average from clean segments only prevents
high-power noise segments from distorting the reference.

The function sets spec.normalised = true and does nothing if it is called
again, so spectra are never divided twice. It must run after sf_flag_outliers,
because it needs spec.keep.

4. nclust = sf_nclusters(cfg, spec)
-----------------------------------

Mode 'fixed': uses cfg.nclust.k for all channels.

Mode 'optimal': per channel, repeats k-means + silhouette evaluation
cfg.nclust.niter times, each time testing k = mink..maxk (never more than the
number of kept segments minus one), and then picks k from the repetitions
(cfg.nclust.select). Every repetition is seeded deterministically when
cfg.seed is set, also in parallel. This is the slowest step. Cached in
cfg.dir.nclust.

The repetitions (allk, allsilh) are cached, but the choice of k from them is
not. Changing cfg.nclust.select therefore re-picks k in a moment.

5. clu = sf_cluster(cfg, spec, nclust)
--------------------------------------

Per channel: k-means with cosine distance (cfg.cluster.replicates replicates)
initialises a Gaussian mixture model (fitgmdist; regularisation
cfg.cluster.regu, covariance type cfg.cluster.covtype). The mixture means are
the cluster spectra (clu.gmm). The plain means of the segments assigned to
each cluster are stored as well (clu.km). Cosine distance compares the shape
of the spectra, irrespective of their overall level.

clu.id gives the cluster of every segment (NaN = segment removed as an
outlier) and clu.pt the percentage of kept segments in each cluster. Cached in
cfg.dir.fingerprint.

6. peaks = sf_peaks(cfg, clu)
-----------------------------

For every cluster spectrum:

  - the spectrum is interpolated onto a uniform frequency grid
    (cfg.peaks.gridstep, pchip interpolation),
  - smoothed with a Savitzky-Golay filter (cfg.peaks.smoothhz, sgorder),
  - all local maxima are found (findpeaks) and those outside the bands are
    dropped,
  - a maximum is kept as a peak if its prominence is at least max(minprom x
    reference, minpromabs). The reference level is set by cfg.peaks.promref
    (whole spectrum, all bands, or the peak's own band),
  - if no peak is left and cfg.peaks.fallback = 'max', the maximum inside the
    bands is used instead,
  - unless cfg.peaks.choose = 'all', only one peak per channel and band is
    kept ('highamp': the highest; 'longest': the peak of the cluster that
    contains most segments).

Peak extraction is not cached: it is fast and is repeated every time. See
section 10 for how to judge and tune the peak settings.

IMPORTANT: if you run the steps separately, run them in the order above. In
particular, run sf_flag_outliers AND sf_normalise_spectra BEFORE sf_nclusters.
Otherwise the saved results refer to unfiltered or unnormalised data and will
not match later runs through sf_fingerprint.


5. SAVING AND RE-USING INTERMEDIATE RESULTS (CACHES)
====================================================

Three folders, defined by you, hold the intermediate results. <N> stands for
cfg.sub.

  cfg.dir.spectra      sub<N>_spectra.mat: segment spectra (raw power)
  cfg.dir.nclust       sub<N>_nclust.mat: results of the k search
  cfg.dir.fingerprint  sub<N>_clusters.mat: clustered spectra
  cfg.dir.fingerprint  cfg.mat: the full settings of the run. One file per
                       folder, not per participant. Written by sf_fingerprint
                       and needed by sf_fingerprint_redo_peaks
  cfg.save             any file name you choose: the final fp structure of
                       sf_fingerprint

Leave a folder empty ('') to switch saving/loading of that step off. Use
different folders for different analysis versions, e.g. results\v1_seg3s\...
and results\v2_seg5s\...

How it works: when a step is run, it looks for its file. If the file exists
and was made from the same data and settings, it is loaded. Otherwise the step
is computed and the file is written (overwriting an old, non-matching file,
with a warning: "sf:cachemismatch").

What makes a saved result invalid (-> recomputed):

Spectra:

  - different input data (channels, sampling rate, length, values)
  - any cfg.spectra setting except overwrite and normalise. The cached spectra
    are raw power, so switching between 'ratio' and 'none' does not trigger a
    recomputation of the spectra.

Number of clusters:

  - different spectra (this includes a different outlier removal and a
    different normalisation)
  - cfg.nclust.mink, maxk, niter, distance
  - cfg.seed
  - NOT: cfg.nclust.select and cfg.nclust.parallel. Changing 'select' re-picks
    k from the saved repetitions in a moment.

Clusters:

  - different spectra (including outlier removal and normalisation)
  - a different number of clusters (k) in any channel
  - cfg.cluster.regu, replicates, distance, covtype
  - cfg.seed

Peaks:

  - nothing is cached; peaks are computed every time (fast).

cfg.mat:

  - sf_fingerprint rewrites it whenever the settings of the current run differ
    from the saved ones. It therefore always reflects the last sf_fingerprint
    run in that folder. Use one folder per analysis version, and run all
    participants of a version with the same settings.

Forcing a recomputation: set cfg.spectra.overwrite, cfg.nclust.overwrite or
cfg.cluster.overwrite to true (remember to set it back to false).

Note: the spectra step still needs the data to be loaded, because the data are
compared with the saved file. To skip loading altogether, run only the peaks
(section 7).

Note: with cfg.seed = [] (random), results differ every time something is
recomputed. Saved files are still loaded as usual. For reproducible results
set an integer seed.

Note: cache files made with an older version of the toolbox, in which the
spectra were normalised before the outliers were removed, contain normalised
power and are not valid any more. Delete them or use new folders (new
runname).


6. ALL CFG OPTIONS (default in brackets)
========================================

All defaults are set in sf_defaults.m, which fills in every missing field and
checks the choices. You only need to specify what differs from the default.

Top level
---------

  cfg.sub              participant number or label used in the file names,
                       e.g. 14 (''). Required if any cfg.dir.* is set
  cfg.dir.spectra      folder for the spectra cache ('' = off)
  cfg.dir.nclust       folder for the number-of-clusters cache ('' = off)
  cfg.dir.fingerprint  folder for the clusters cache and cfg.mat ('' = off)
  cfg.save             file for the final output of sf_fingerprint ('' = do
                       not save)
  cfg.keepspectra      'yes' | 'no' - keep segment spectra in the final output
                       ('yes')
  cfg.seed             integer for reproducible results ([] = random)
  cfg.verbose          true | false (true)

Spectra (cfg.spectra.*)
-----------------------

  method     'mtmfft' | 'mtmconvol' ('mtmfft'). With 'mtmconvol' the power is
             computed in sliding windows inside each segment (window length
             t_ftimwin, windows 0.25 s apart) and averaged over time
  segsize    segment length in seconds (3). Longer segments give a better
             frequency resolution but fewer segments
  overlap    overlap between segments, 0..1 (0.5)
  foi        frequencies of interest; default is a semi-log grid:
             unique([.25:.25:15 15:.5:20 20:40 40:2:60 60:5:120]). Actual
             frequencies are the nearest FFT bins; duplicate bins are removed.
             The clustering uses all of these frequencies, the peaks only
             those inside the bands
  t_ftimwin  window length in seconds per frequency, only used by mtmconvol (3
             ./ foi, i.e. 3 cycles; never longer than segsize)
  tapsmofrq  multitaper smoothing in Hz (2). FieldTrip applies it as
             plus/minus this value, so 2 means a smoothing box 4 Hz wide.
             Larger = smoother spectra and broader peaks
  taper      'dpss' | 'hanning' ('dpss')
  pad        'nextpow2' or a length in seconds (a number, at least segsize)
             ('nextpow2'). With a number P the FFT bin width is 1/P Hz, e.g.
             pad = 4 gives 0.25 Hz bins
  chans      [] = all channels; numeric indices; or labels / FieldTrip channel
             groups, e.g. {'EEG'} or {'all','-EOG'}
  normalise  'ratio' (divide by the grand-average spectrum of the clean
             segments, step 3) | 'none' ('ratio')
  overwrite  true = recompute and overwrite the cache (false)

Outliers (cfg.outliers.*)
-------------------------

  zcutoff  z-score cutoff on the mean segment power (1.5). Lower = more
           segments removed
  tail     'upper' (high power only) | 'both' | 'none' ('upper')

Number of clusters (cfg.nclust.*)
---------------------------------

  mode       'optimal' | 'fixed' ('optimal')
  k          number of clusters if mode is 'fixed' (10)
  mink       smallest k tested (1). If evalclusters complains about k = 1 with
             the silhouette criterion, use 2
  maxk       largest k tested (10)
  niter      repetitions of the k-means/silhouette search (1000). Use fewer
             (e.g. 100) while testing
  select     how to pick k from the repetitions ('silh'):
      'silh'  k of the repetition with the best silhouette
      'mode'  most frequent k
      'max'   largest k found
  distance   'cosine'
  parallel   true | false - use parfor if available (true)
  overwrite  true = recompute and overwrite the cache (false)

Clustering (cfg.cluster.*)
--------------------------

  regu        regularisation value of the Gaussian mixture model (0.12)
  replicates  k-means replicates used to initialise the mixture (10)
  distance    'cosine'
  covtype     'full' | 'diagonal' ('full')
  overwrite   true = recompute and overwrite the cache (false)

Peaks (cfg.peaks.*)
-------------------

  bands       Nx2 cell {name, [lo hi]; ...}. Default: {'delta',[1 4];
              'theta',[4 8]; 'alpha',[8 13]; 'beta1',[13 20]; 'beta2',[20 30];
              'gamma',[30 120]}
              Bands are [lo, hi): a peak at exactly the upper edge belongs to
              the next band. The band with the highest upper edge is
              inclusive. Frequencies in gaps between bands, or outside all
              bands, are ignored (peaks there are dropped). With contiguous
              edges, e.g. [4 8], [8 13], there are no gaps; with edges such as
              [4.1 8], peaks between 4 and 4.1 Hz are dropped.
  source      'gmm' (mixture means) | 'km' (plain cluster means) ('gmm')
  minprom     minimum peak prominence as a fraction of the reference level
              (0.05). Lower = more peaks. The reference level is set by
              promref
  promref     what the minimum prominence is relative to ('band'):
      'max'      the maximum of the whole smoothed cluster spectrum
      'inband'   the maximum over all frequencies inside any band
      'band'     the maximum inside the peak's own band. Noise in a high band
                 then only raises the threshold of that band
  minpromabs  absolute minimum prominence, in the units of the spectrum (0 =
              off). A peak must pass both this and the relative criterion.
              Meaningful with normalise = 'ratio' only
  minheight   minimum peak height (0)
  smoothhz    width of the Savitzky-Golay smoothing window in Hz (2; 0 = no
              smoothing). Larger = smoother, fewer peaks, close peaks can
              merge. The window length in grid points is smoothhz / gridstep,
              made odd and at least sgorder + 1
  sgorder     polynomial order of the smoothing filter (3)
  gridstep    step of the uniform frequency grid used for smoothing, in Hz
              (0.25). Finer than the FFT resolution only interpolates
  fallback    'none' | 'max'. With 'max', a cluster without any peak inside
              the bands gets its maximum (inside the bands) as a peak ('none')
  choose      which peaks are kept per channel and band ('highamp'):
      'highamp'  the peak with the largest height (one value per channel and
                 band)
      'all'      every peak that was found
      'longest'  the peak of the cluster with the most segments (largest pt).
                 If this cluster has several peaks in the band, the highest of
                 them; ties in pt are resolved by height


7. REDOING THE PEAKS OF A SAVED RUN
===================================

sf_fingerprint_redo_peaks redoes only the peak extraction of a run that was
saved earlier and returns the same fp structure as sf_fingerprint. No data are
needed and nothing slow is recomputed, so it takes seconds per participant.

The settings of the original run (spectra, outliers, nclust, cluster, peaks,
...) are loaded from the cfg.mat that sf_fingerprint saved in the fingerprint
folder, so they cannot get out of sync with the saved spectra and clusters.
You only give what changes.

    cfgnew = [];
    cfgnew.dir.fingerprint = fullfile(DIR.results, 'fingerprint', runname);
    cfgnew.sub             = 1;
    cfgnew.save            = fullfile(cfgnew.dir.fingerprint, 'sub1_fp2.mat');
    cfgnew.peaks.minprom   = 0.05;     % list only what should change
    cfgnew.peaks.promref   = 'band';
    cfgnew.peaks.choose    = 'highamp';
    fp = sf_fingerprint_redo_peaks(cfgnew);
    disp(fp.peaks.table)

Fields of cfgnew (dir.fingerprint and sub are required, the rest is optional):

  dir.fingerprint          folder of the run, as in the original run
                           (required)
  sub                      participant, as in the original run (required)
  peaks.*                  any cfg.peaks option. They replace the saved ones
                           field by field; all others stay as in the original
                           run
  save                     file name for the new fp. Default: not saved. An
                           earlier fp file is never overwritten
  dir.spectra, dir.nclust  only needed if these folders were moved
  verbose, keepspectra     as in sf_defaults

IMPORTANT: the save field belongs to the structure you pass to the function.
Writing cfg.save = ... instead of cfgnew.save = ... (a different variable) is
silently ignored and nothing is saved.

Other fields (spectra, outliers, nclust, cluster, seed) cannot be changed
here, because the saved clusters were made with the original ones. They are
ignored with a warning. Use sf_fingerprint for that.

What is loaded:

  sub<N>_clusters.mat  the clusters (required)
  cfg.mat              the settings of the run, written by sf_fingerprint
  sub<N>_spectra.mat   the spectra, to rebuild fp.spec (outlier flags and
                       normalisation are redone from the saved settings)
  sub<N>_nclust.mat    the repetitions of the k search, to rebuild fp.nclust

If cfg.mat does not exist (the run was made with an older version), a reduced
fp is returned (fp.spec and fp.nclust contain only what is stored in the
cluster file) and all cfg.peaks options that you do not give take their
DEFAULT values, which may differ from the original run. A warning says so.
Running sf_fingerprint once for that participant (everything is loaded from
the caches) writes cfg.mat.

Because cfg.mat reflects the last sf_fingerprint run in the folder, run all
participants of one analysis version with the same settings. To keep results
with different peak settings apart, save them under different file names
(cfgnew.save), e.g. sub1_fingerprint_band.mat.

Example for all participants:

    fpdir = fullfile(DIR.results, 'fingerprint', runname);
    for isub = goodsub
        cfg_redo = [];
        cfg_redo.dir.fingerprint = fpdir;
        cfg_redo.sub             = isub;
        cfg_redo.save            = fullfile(fpdir, sprintf('sub%d_fp2.mat', isub));
        cfg_redo.peaks.promref   = 'band';
        fp = sf_fingerprint_redo_peaks(cfg_redo);
    end


8. OUTPUT STRUCTURES
====================

fp = sf_fingerprint(cfg, data) (and sf_fingerprint_redo_peaks):

  fp.spec    segment spectra and info (spec.pow, freq, label, keep, nremoved,
             ...). spec.pow is removed if keepspectra = 'no'
  fp.nclust  see below
  fp.clu     see below
  fp.peaks   see below
  fp.freq    frequency axis
  fp.label   channel labels
  fp.cfg     the full cfg including all defaults

spec (from sf_prepare_spectra, sf_flag_outliers, sf_normalise_spectra):

  pow         segments x channels x freqs (normalised if requested)
  freq        frequency axis
  label       channel labels used
  chansel     indices of those channels in the input data
  pp          grand-average spectrum (1 x freqs). After sf_normalise_spectra:
              the spectrum of the kept segments that was used for the
              normalisation
  keep        segments x channels, true = segment used
  nremoved    1 x channels, number of removed segments
  normalised  true once the normalisation step has run
  cfg         the cfg.spectra that was used

nclust (from sf_nclusters):

  k        1 x channels, chosen number of clusters
  allk     channels x niter, optimal k of each repetition
  allsilh  channels x niter, silhouette value of each repetition
  mode     'optimal' or 'fixed'
  select   selection rule used ('silh', 'mode', 'max' or 'fixed')
  cfg      the cfg.nclust that was used

clu (from sf_cluster):

  gmm    maxk x freqs x channels, mixture means (NaN-padded)
  km     maxk x freqs x channels, plain cluster means
  id     segments x channels, cluster of each segment (NaN = segment was
         removed as an outlier)
  pt     maxk x channels, % of kept segments in each cluster
  k      1 x channels, number of clusters
  freq   frequency axis
  label  channel labels
  cfg    the cfg.cluster that was used

peaks (from sf_peaks):

  table     one row per peak, with the variables:
      chan        channel number
      label       channel label
      cluster     cluster number within the channel
      band        band name
      freq        peak frequency (Hz)
      height      height of the smoothed spectrum at the peak (use it as peak
                  amplitude)
      prominence  prominence (NaN for fallback peaks)
      pt          % of segments in that cluster
      fallback    true if the peak is a fallback maximum
      nfound      number of peaks that were found in this channel and band
                  before choosing
  count     channels x bands, number of peaks per band (after choosing)
  countall  channels x bands, number of peaks per band before choosing
  bands     band names
  edges     band edges (nbands x 2)
  label     channel labels
  grid      uniform frequency grid used for smoothing
  smooth    maxk x grid x channels, smoothed cluster spectra (plot against
            grid to check peak detection)
  cfg       the cfg.peaks that was used (including the Savitzky-Golay frame
            length)


9. TYPICAL USE CASES
====================

1. Run everything for one participant

       fp = sf_fingerprint(cfg, data);

   Run it again with unchanged settings: spectra, k and clusters are loaded
   from disk.

2. Several participants

   Loop over them, load each participant's data, and give each its own cfg.sub
   (and cfg.save). Keep the loop variable separate from cfg fields you do not
   want to overwrite, and cut the data with a separate variable (cfg_cut). All
   participants of one analysis version should use the same settings and the
   same folders.

3. Try other peak settings (fast, no data needed)

       cfgnew = [];
       cfgnew.dir.fingerprint = cfg.dir.fingerprint;
       cfgnew.sub             = 1;
       cfgnew.peaks.minprom   = 0.03;
       fp = sf_fingerprint_redo_peaks(cfgnew);
       disp(fp.peaks.table)

   This is the last section of sf_main.m (details in section 7). Plot
   fp.peaks.smooth against fp.peaks.grid to judge the result (section 10).
   Alternatively, sf_peaks can be called directly on the saved clusters:

       cfgd = sf_defaults(cfg);
       S    = load(sf_cachefile(cfgd, 'fingerprint'));    % S.clu
       cfg.peaks.minprom = 0.03;
       pk   = sf_peaks(cfg, S.clu);

4. A real peak is missed because of high-amplitude noise elsewhere in the
   spectrum

   If 'max' is used for promref, the minimum prominence is a fraction of the
   maximum of the whole cluster spectrum, so a very high value at some other
   frequency (e.g. noise in the beta or gamma range) raises the threshold for
   every peak. Judge each peak against its own band instead:

       cfgnew.peaks.promref    = 'band';
       cfgnew.peaks.minprom    = 0.05;
       cfgnew.peaks.minpromabs = 0.02;    % optional floor, see below

   In a band without a real peak the band maximum is small, so a purely
   relative threshold becomes tiny and small ripples would count as peaks.
   minpromabs sets a floor in absolute units (with ratio normalisation, 1 =
   average power). Choose it by looking at fp.peaks.table.prominence of peaks
   you consider real versus spurious. Peak counts will usually go up with
   promref = 'band', so check a few participants first.

5. Pick k differently

       cfg.nclust.select = 'mode';

   The repetitions are loaded from disk, k is re-picked. Because k changes,
   the clusters are recomputed (the cluster file no longer matches).

6. A new analysis version (e.g. 5 s segments)

       runname = 'v2_seg5s';          % -> new cfg.dir.* folders
       cfg.spectra.segsize = 5;

   Everything is recomputed and saved in the new folders; the old version
   stays untouched.

7. Fixed number of clusters (skips the slow search)

       cfg.nclust.mode = 'fixed';
       cfg.nclust.k    = 6;

8. Change the outlier criterion

       cfg.outliers.zcutoff = 2.5;   % or   cfg.outliers.tail = 'both';

   The spectra are loaded; the outlier flags, the normalisation, k and the
   clusters are recomputed. Compare fp.spec.nremoved between versions to see
   how many segments each criterion removes.

9. Switch the normalisation off or on

       cfg.spectra.normalise = 'none';

   The spectra are loaded from the cache (they are stored as raw power); k and
   the clusters are recomputed.


10. CHOOSING AND CHECKING SETTINGS
==================================

There are no universally correct values. The notes below explain what each
group of settings does and what to look at when you tune it.

Segments, padding and frequencies
---------------------------------

  - Segment length (cfg.spectra.segsize) sets the frequency resolution
    (roughly 1/segsize Hz before tapering). Longer segments resolve
    low-frequency peaks better but give fewer segments to cluster: 7 minutes
    with 50% overlap give 419 segments at 2 s and 209 at 4 s.
  - Padding and foi. With cfg.spectra.pad = P (seconds) the FFT bins are 1/P
    Hz wide. Choose P so that this matches the finest step in foi: foi in 0.25
    Hz steps goes with pad = 4. If foi is finer than the bins, several
    requested frequencies fall on the same bin and duplicates are removed
    (warning). If it does not line up with the bins, frequencies are mapped
    unevenly. Padding interpolates the spectrum; it does not add true
    resolution.
  - Smoothing (cfg.spectra.tapsmofrq) trades resolution for smoother spectra.
    It is the half-width in Hz.
  - Frequency range. The clustering uses all frequencies in foi, but peaks are
    only searched inside the specified bands. Frequencies above the highest
    band edge therefore influence the clusters but never produce a peak.
    Include them only if you want them to take part in the clustering (e.g. to
    let line noise at 50/60 Hz separate noisy segments).

Outliers
--------

The outlier measure is the z-score of the mean (provisionally normalised)
power of each segment. For normally distributed values, a cutoff of 1.5
removes about 7% of the segments of a channel (upper tail), and 2.5 less than
1%. Real data are skewed, so check fp.spec.nremoved. Segments with strong
low-frequency peaks have a high mean power and can be flagged first, so a low
cutoff may remove exactly the segments that contain the peaks you are looking
for. If you get fewer or less consistent peaks than expected, try a higher
cutoff.

Number of clusters
------------------

The silhouette search with niter = 1000 repetitions is the slowest step. While
testing other settings, niter = 100 is about ten times faster (changing niter
invalidates the nclust cache, so keep a separate runname for tests). With mink
= 1 the solution "one cluster" is allowed; use mink = 2 if evalclusters
complains. If the optimal k of the repetitions is always far below maxk (check
max(fp.nclust.allk(:))), raising maxk is unlikely to change anything.

Peak detection
--------------

  - minprom and promref. A peak must stand out by at least minprom x
    reference. With promref = 'max' the reference is the highest point of the
    spectrum. Example: alpha maximum 1.2, noise in the gamma range up to 3.0,
    minprom = 0.05. Every peak then needs a prominence of 0.15, and a real
    alpha peak with prominence 0.10 is rejected. With promref = 'band', alpha
    is judged against 0.05 x 1.2 = 0.06 and gamma against 0.15. 'inband' only
    helps if the large values lie outside all bands.
  - minpromabs is a floor in absolute units that guards against ripples in
    flat bands (relevant for promref = 'band'). Set it between the prominences
    of peaks you consider real and spurious.
  - smoothhz and gridstep. More smoothing gives fewer, broader peaks and can
    merge neighbouring peaks. A gridstep finer than the FFT resolution only
    interpolates.
  - choose. 'highamp' gives one peak per channel and band (the highest), which
    is what group-level analyses with one value per participant, channel and
    band need. 'all' keeps every peak, e.g. to study several alpha peaks.
    Check fp.peaks.table.nfound to see how often several peaks competed.
  - Bands. Contiguous edges ([4 8], [8 13], ...) never drop a peak in a gap.
    If you use gaps on purpose (e.g. [4.1 8]), peaks that fall into them are
    lost.
  - No minimum distance between peaks is enforced. Shoulders or neighbouring
    maxima within one band are separate peaks, and choose decides which one is
    kept.

Looking at the cluster spectra and peaks
----------------------------------------

Always check a few channels visually before running a whole sample:

    ichan = 10;                        % channel to inspect
    figure; hold on
    for ik = 1:fp.clu.k(ichan)
        plot(fp.peaks.grid, fp.peaks.smooth(ik, :, ichan));
    end
    t = fp.peaks.table(fp.peaks.table.chan == ichan, :);
    plot(t.freq, t.height, 'ko', 'MarkerFaceColor', 'k');   % peaks
    xlabel('Frequency (Hz)'); ylabel('Normalised power');
    title(fp.label{ichan});


11. USING THE PEAKS AT GROUP LEVEL (OPTIONAL)
=============================================

This section is not part of the pipeline. It describes how the peak tables of
many participants are typically combined.

One value per participant, channel and band:

With cfg.peaks.choose = 'highamp' every channel has at most one peak per band,
so the tables can be turned into arrays. Start with NaN, not zeros, so that
"no peak" is not mistaken for 0 Hz:

    freq_peak = NaN(nsub, nchan, nbands);
    ampl_peak = NaN(nsub, nchan, nbands);
    for isub = goodsub
        ic = isub == goodsub;
        load(sprintf('%ssub%d_fp2.mat', fpdir, isub), 'fp');
        T = fp.peaks.table;
        for ichan = 1:nchan
            for iband = 1:nbands
                sel = T.chan == ichan & strcmp(T.band, fp.peaks.bands{iband});
                if any(sel)
                    freq_peak(ic, ichan, iband) = T.freq(sel);
                    ampl_peak(ic, ichan, iband) = T.height(sel);
                end
            end
        end
    end

All participants must be run with the same bands, and fp.label must be the
same for all of them. With choose = 'all' a channel can have several values
per band, and the assignment above would fail.

Prevalence:

The percentage of participants with a peak per channel and band is prev =
squeeze(sum(~isnan(freq_peak), 1)) / nsub * 100. This can be shown as a
topography per band with ft_topoplotER.

Smoothing across neighbouring electrodes:

To gain usable channels, peak frequencies and amplitudes can be smoothed
across neighbouring electrodes. Three things go wrong easily: "no peak"
entries must be NaN and must be ignored (not averaged in as 0), neighbours
must be looked up by label (not by position in a list), and a mean of two
different peaks is not a peak that anyone has.

The optional helper sf_spatial_smooth.m does a distance-weighted version:
Gaussian weights over the distance between electrodes, with missing values
ignored and the weights renormalised over the electrodes that do have a value.
Use as [out, wsum] = sf_spatial_smooth(X, pos, sigma, 'minw', 0.5), with X =
participants x channels (NaN = no peak), pos = electrode positions (channels x
3, in the order of fp.label) and sigma in the same units as pos. Options:
'cutoff' (kernel width in sigmas, default 2.5), 'minw' (minimum summed weight,
otherwise NaN, default 0.5) and 'fillonly' (keep real peaks and only fill
gaps, default false). Smoothed prevalence maps mean "a peak in the
neighbourhood" and should not be compared directly with unsmoothed maps.


12. TROUBLESHOOTING
===================

* "Nothing is saved / files are not found"

  Check which folder and file name are in use:

       cfgd = sf_defaults(cfg);
       sf_cachefile(cfgd, 'spectra')

  An empty result means cfg.dir.spectra is empty in the cfg that reaches the
  function (cfg overwritten by another FieldTrip call, settings section not
  re-run, or an older copy of the functions earlier on the path: check "which
  sf_prepare_spectra -all"). The error "cfg.sub must be set" means a cfg.dir
  folder is defined but cfg.sub is empty.

* "The new fingerprints from sf_fingerprint_redo_peaks are not saved"

  The function saves only if the structure you pass to it contains a field
  save. Check that you wrote cfg_redo.save = ... and not cfg.save = ...
  (another variable). The original fp file is never overwritten, so choose a
  new file name.

* "A step is recomputed although nothing changed"

  Look for the warning "sf:cachemismatch" at the start of the run. Then find
  out what differs between the saved file and the current data (data
  checksums, kept segments, niter, maxk, seed, ...). Typical causes:

    - the data were cut differently (different length/start)
    - the steps were run in a different order when the file was made:
      sf_flag_outliers and sf_normalise_spectra must run before sf_nclusters,
      otherwise the file has no record of the kept segments and the
      normalisation
    - a seed or niter that was changed for a test run
    - the file was made with an older version of the toolbox (normalisation
      before outlier removal)

  Make a copy of the old file before re-running, because a mismatch overwrites
  it.

* "sf_fingerprint_redo_peaks warns that cfg.mat is not found"

  The run was made before cfg.mat existed. You get a reduced fp, and the peak
  options that you do not specify take their default values instead of those
  of the original run. Run sf_fingerprint once for that participant
  (everything is loaded from the caches) to write cfg.mat.

* "Outlier flags of the spectra do not match the saved clusters"

  The spectra file and the cluster file are not from the same run (different
  outlier or normalisation settings, or files from different folders). Check
  the folders and, if in doubt, recompute with a new runname.

* "Cannot find channel(s)" or wrong channels selected

  cfg.spectra.chans is resolved with ft_channelselection. Check spec.label
  after sf_prepare_spectra.

* "evalclusters complains about k = 1"

  Set cfg.nclust.mink = 2.

* "Duplicate frequency bins removed" or "output frequencies are different from
  input frequencies"

  foi is finer than the FFT resolution, so several requested frequencies fall
  on the same bin. This is harmless, but you can avoid it by choosing pad so
  that 1/pad matches the foi step (pad = 4 for 0.25 Hz).

* "Too many / too few peaks"

  Adjust cfg.peaks.minprom (lower = more peaks) and cfg.peaks.smoothhz (larger
  = smoother). Use cfg.peaks.fallback = 'max' to make sure every cluster gets
  a peak.

* "Real peaks are missing"

  Look at the smoothed cluster spectrum (section 10). If a very high value at
  another frequency lifts the prominence threshold, use cfg.peaks.promref =
  'band' (with a small minpromabs). If many segments with peaks are removed,
  check fp.spec.nremoved and try a higher cfg.outliers.zcutoff.

* "Results differ from an earlier analysis script"

  Compare, in this order: the outlier measure and cutoff, whether the
  normalisation uses clean segments (now the case), pad and foi, the band
  edges, the smoothing (the toolbox smooths with a fixed width in Hz on a
  uniform grid, not over a fixed number of points on the original frequency
  axis), the minimum distance between peaks (not used here), the number of
  segments and the data length. Change one thing at a time, using a lower
  niter (e.g. 100) and a new runname for each test.

* "Cache folders on OneDrive / network drives behave oddly"

  Cloud-synced folders and shortcuts can cause file-not-found problems. Use a
  plain local folder for results if this happens.

* Large files

  The spectra and the final output are saved in MATLAB's v7.3 format, so they
  can exceed 2 GB. cfg.keepspectra = 'no' keeps fp small.


13. FILE OVERVIEW
=================

  sf_main.m                    example script (settings, run, peaks-only
                               section)
  sf_fingerprint.m             runs the whole pipeline
  sf_fingerprint_redo_peaks.m  redoes only the peaks of a saved run (no data
                               needed)
  sf_defaults.m                all default values and option documentation
  sf_prepare_spectra.m         segment spectra (cached)
  sf_flag_outliers.m           outlier segment removal
  sf_normalise_spectra.m       ratio normalisation on the clean segments
  sf_nclusters.m               optimal number of clusters (cached)
  sf_cluster.m                 k-means + Gaussian mixture clustering (cached)
  sf_peaks.m                   peak finding and band assignment
  sf_chan_data.m               helper: kept segments of one channel
  sf_assign_band.m             helper: frequency -> band index
  sf_cachefile.m               helper: path of a cache file
  sf_datasig.m                 helper: signature of the data (for cache
                               checks)
  sf_sigmatch.m                helper: compares signatures (for cache checks)
  sf_spatial_smooth.m          optional helper for group-level analysis:
                               distance-weighted smoothing across electrodes
                               (not part of the pipeline)



