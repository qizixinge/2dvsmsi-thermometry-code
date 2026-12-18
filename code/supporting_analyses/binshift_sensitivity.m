% Historical workflow at 5bfff8d. The description below refers to that checkout.
% Purpose: sensitivity of the reported results to the per-bin readout shift that the 2DVSMSI reconstruction omits.
% The sequence excites 12 frequency bins and does not demodulate a bin at its centre frequency f (ADC frequency offset
% 0), so the content of bin b is displaced along the readout (image rows) by f_b/BWpx pixels (BWpx = 1/(N*dwell)
% = 1923.08 Hz).  This script (specification: tests/BINSHIFT_SPEC.md)
%   Step 1  determines the sign of the displacement from the uncorrected per-bin images (rod-end centroid midpoints,
%           pre-specified settings and decision rule) and stops if the rule says "undetermined";
%   Step 2  reconstructs all 9 time points x PFA/Full from the raw .dat files with s = 0 and with the correction of the
%           sign found (binshift_reconstruct: the code/MAP.m steps plus the shift; code/RDNLS.m unchanged), checks that
%           the s = 0 maps equal data/T2MAP_and_img4i_native100.mat exactly, that the s = 0 bin images equal
%           data/binshift_bins_echo1.mat and that the corrected maps equal data/T2MAP_and_img4i_native100_binshift.mat
%           (each derived file is written if it does not exist yet).  Without raw data it says so and uses the
%           derived file of corrected maps instead;
%   Step 3  runs the unchanged code/statistics_analysis_final.m on the tracked maps and on the corrected maps, each in a
%           temporary copy with all outputs redirected (binshift_run_statistics); the run on the tracked maps must
%           reproduce results/numbers.tex, and the reference results and the map files must keep their SHA-256;
%           the unchanged paired cluster-bootstrap tests (paired_bootstrap_tests.m) are then run in the same temporary
%           copies; the run on the tracked maps must reproduce the tracked numbers_paired_tests.tex and
%           paired_tests_results.txt (added 2026-12-17, with more corrected macros in step 4);
%   Step 3b repeats the near-rod ROI-position analysis with each copy's maps and forward calibration slopes (FAR).
%           The tracked maps must reproduce results/numbers_roi_position.tex byte for byte.
%   Step 4  writes output/results/binshift_results.txt (settings, per-file slopes, decision, uncorrected vs corrected
%           table, regression checks) and output/results/numbers_binshift.tex (\nBs... macros) (project.results);
%           reference copies are in results/.
% Nothing in results/ and no tracked data file is written (derived files only when absent).
% The raw .dat files are not distributed, so step 2 normally takes the derived-file branch here.
% Run from MATLAB (R2023a; Statistics and Image Processing Toolboxes):  run code/supporting_analyses/binshift_sensitivity.m
% Use tests/comparison.py for the current comparison.
% Independent check of step 1: python tests/verify_binshift_sign.py.
% Created 2026-12-17 from the one-off analyses of 2026-12-13 (shift) and 2026-12-17 (sign).
here = fileparts(mfilename('fullpath')); root = fileparts(here);
addpath(root); addpath(here);
error('The historical baseline is frozen. Run paper_results for both variants and tests/comparison.py. For the historical workflow use a separate checkout of 5bfff8d.');
project = project_paths();
T_START = tic;
outdir = project.results;                                     % output/results (git-ignored)
if ~isfolder(outdir), mkdir(outdir); end
refdir = project.reference;                                   % results/: reference (uncorrected) statistics of the paper
watch_dirs = {refdir};
paired_ref = refdir;                                          % reference output of the paired tests (results/)
PAIRED_SCRIPT = 'paired_bootstrap_tests.m';                   % unchanged paired cluster-bootstrap tests
OUT_TXT = fullfile(outdir,'binshift_results.txt');
OUT_TEX = fullfile(outdir,'numbers_binshift.tex');
previous = containers.Map('KeyType','char','ValueType','char');
if isfile(OUT_TEX), previous = binshift_read_macros(OUT_TEX); end
SCRIPT_NAME = 'code/supporting_analyses/binshift_sensitivity.m';
TRACKED_MAPS = fullfile(project.data,'T2MAP_and_img4i_native100.mat');
BINS_FILE = fullfile(project.data,'binshift_bins_echo1.mat');
MAPS_FILE = fullfile(project.data,'T2MAP_and_img4i_native100_binshift.mat');
files_pfa  = {'meas_MID00570_FID02828_pulseq.dat','meas_MID00576_FID02834_pulseq.dat','meas_MID00582_FID02840_pulseq.dat', ...
              'meas_MID00588_FID02846_pulseq.dat','meas_MID00594_FID02852_pulseq.dat', ...
              'meas_MID00600_FID02858_pulseq.dat','meas_MID00606_FID02864_pulseq.dat', ...
              'meas_MID00612_FID02870_pulseq.dat','meas_MID00618_FID02876_pulseq.dat'};   % as code/reconstruct_all.m
files_full = {'meas_MID00572_FID02830_pulseq.dat','meas_MID00578_FID02836_pulseq.dat','meas_MID00584_FID02842_pulseq.dat', ...
              'meas_MID00590_FID02848_pulseq.dat','meas_MID00596_FID02854_pulseq.dat', ...
              'meas_MID00602_FID02860_pulseq.dat','meas_MID00608_FID02866_pulseq.dat', ...
              'meas_MID00614_FID02872_pulseq.dat','meas_MID00620_FID02878_pulseq.dat'};
NUM = 9;
TIMING = {'nFitMedian','nFitMin','nFitMax'};                  % fitting-time macros: not results
L = {};                                                       % lines of binshift_results.txt
RUN = {};                                                     % run-dependent lines (date, mode, timings)

%% ---- settings ---------------------------------------------------------------------------------------------
P = binshift_params(fullfile(project.root,'sequence'));       % stops if the .seq files disagree
Rr = load(fullfile(project.data,'ROI_and_tempr_resolved.mat'));
geo = analysis_geometry(Rr,'centered-fft-v1');
px_mm = geo.px_100(1);                                        % readout (row) pixel size, mm
theory = 1000/P.bw_px_hz;                                     % expected |slope|, px per kHz
[fmax, jmax] = max(abs(P.freq_hz));
shift_max_px = fmax/P.bw_px_hz;  shift_max_mm = shift_max_px*px_mm;
raw_names = [files_pfa files_full];
raw_ok = cellfun(@(f) isfile(fullfile(project.raw,f)), raw_names);
PAIRED_FILES = {fullfile(paired_ref,'numbers_paired_tests.tex'), fullfile(paired_ref,'paired_tests_results.txt')};
hash0 = hash_list(watch_dirs, project.data, PAIRED_FILES);
written = {};                                                 % derived files written in this run

L{end+1} = 'Bin-shift sensitivity analysis (specification: see the header of the script)';
L{end+1} = sprintf('GENERATED by %s; do not edit.', SCRIPT_NAME);
L{end+1} = '';
L{end+1} = '== Settings ==';
L{end+1} = sprintf('bin centre frequencies (reconstruction bin order), Hz: %s', mat2str(P.freq_hz));
L{end+1} = sprintf('checked against the sequence files: %s', strjoin(P.seq_checked,', '));
L{end+1} = sprintf('readout: %d samples, dwell %.1f us, ADC frequency offset 0 -> %.2f Hz per pixel', P.nsamp, P.dwell_s*1e6, P.bw_px_hz);
L{end+1} = sprintf('expected |midpoint slope| = 1000/(Hz per pixel) = %.4f px/kHz', theory);
L{end+1} = sprintf('readout pixel size (analysis_geometry px_100(1)): %.4f mm', px_mm);
L{end+1} = sprintf('largest |bin offset| %.1f kHz (bin %d) -> shift %.3f px = %.3f mm', fmax/1000, jmax, shift_max_px, shift_max_mm);
L{end+1} = sprintf('per-bin shift used for the correction, px (s = +1): %s', mat2str(P.freq_hz/P.bw_px_hz, 4));
L{end+1} = sprintf(['centre echoes of the bin images: echo e of imagemag(:,:,:,e) takes its k-space centre from train echo ctrech(e) = %s ' ...
    '(binshift_dataSOS.m), TE = ctrech(e) x tesp, tesp = %g ms (%s) -> TE %s ms; the sign test uses echo 1 (%g ms), the raw-data-only ' ...
    'sensitivity echo 2 (%g ms); the T2 fit uses %s ms'], mat2str(P.ctrech), P.tesp_s*1e3, strjoin(P.tesp_checked,', '), ...
    mat2str(P.centre_echo_ms), P.centre_echo_ms(1), P.centre_echo_ms(2), mat2str(P.centre_echo_ms(2:4)));

%% ---- step 1: sign test ------------------------------------------------------------------------------------
recon0 = [];
if ~isfile(BINS_FILE)
    if ~all(raw_ok)
        error('binshift:NoBins', ['Derived file %s is missing and the raw data are not available (%d of 18 files found in %s). ' ...
            'Fix: restore the file from the repository, or place the 18 raw .dat files listed in this script in %s ' ...
            '(or set VSMSI_RAW_DIR to their folder) so that the file can be rebuilt.'], BINS_FILE, nnz(raw_ok), project.raw, project.raw);
    end
    fprintf('Step 1: %s not found; reconstructing the s = 0 bin images from raw data to write it.\n', BINS_FILE);
    recon0 = recon_all(project, files_pfa, files_full, 0);
    bins = squeeze(recon0.bins(:,:,:,1,:,:));                                     % 100x100x12x9x2, echo 1
    freq_hz = P.freq_hz;
    dims = 'rows (readout) x columns (phase encoding) x bin (reconstruction order, freq_hz) x time point 1-9 x [PFA Full]';
    echo_ms = 8;                                                                 % first centre echo
    note = ['Uncorrected (s = 0) coil-combined magnitude of every bin, first centre echo, from binshift_dataSOS (= code/dataSOS.m). ' ...
            'Written by ' SCRIPT_NAME '.'];
    save(BINS_FILE,'bins','freq_hz','dims','echo_ms','files_pfa','files_full','note','-v7');
    written{end+1} = BINS_FILE;
    clear bins freq_hz dims echo_ms note
end
SB = load(BINS_FILE);
assert(SB.echo_ms == P.centre_echo_ms(1),'binshift:Echo','%s says echo %g ms, binshift_params gives %g ms for centre echo 1. Fix: check the echo spacing.',BINS_FILE,SB.echo_ms,P.centre_echo_ms(1));
assert(isequal(size(SB.bins),[100 100 12 NUM 2]) && isequal(SB.freq_hz,P.freq_hz), 'binshift:BinsFile', ...
    '%s does not hold 100x100x12x9x2 bin images with the frequencies of binshift_params. Fix: delete it and rerun with raw data.', BINS_FILE);
G   = binshift_sign_test(SB.bins, P.freq_hz);
G09 = binshift_sign_test(SB.bins, P.freq_hz, struct('fmin_khz',0.9));
G5  = binshift_sign_test(SB.bins, P.freq_hz, struct('mult',5));

L{end+1} = '';
L{end+1} = '== Step 1: sign test (data/binshift_bins_echo1.mat, uncorrected, first centre echo) ==';
c = G.cfg;
L{end+1} = sprintf('window columns %d-%d; upper half rows %d-%d, lower half rows %d-%d; threshold %g x max of the %d-pixel border; weight magnitude^2; >= %d pixels per half-window', ...
    c.cols(1), c.cols(end), c.top(1), c.top(end), c.bot(1), c.bot(end), c.mult, c.edge, c.minpix);
L{end+1} = sprintf('bins with |f| >= %.1f kHz (%d bins); a file is fitted with >= %d bins having signal in both halves; midpoint m = (upper + lower)/2, m = m0 + k f', ...
    c.fmin_khz, nnz(abs(G.f_khz) >= c.fmin_khz - 1e-9), c.minbins);
L{end+1} = 'per-file slopes (px/kHz): time point, variant, k (midpoint, rows), kp (control, columns), bins used';
vn = {'PFA','Full'};
for v = 1:2
    for t = 1:NUM
        L{end+1} = sprintf('slope tp %d %-4s k %+.9f kp %+.9f bins %d', t, vn{v}, G.K(t,v), G.KP(t,v), G.NB(t,v)); %#ok<SAGROW>
    end
end
nb_fit = G.NB(~isnan(G.K));  n_elig = nnz(abs(G.f_khz) >= c.fmin_khz - 1e-9);
L{end+1} = sprintf('bins used per fitted file: smallest %d, largest %d; bins satisfying |f| >= %.1f kHz: %d', min(nb_fit), max(nb_fit), c.fmin_khz, n_elig);
L{end+1} = sprintf('files fitted %d of %d; mean k %+.9f, SD %.9f, 95%% t interval [%+.9f, %+.9f]', G.n, numel(G.K), G.mean, G.sd, G.ci(1), G.ci(2));
L{end+1} = sprintf('rule 1 (>= %d of 9 per variant with the common sign %+d): PFA %d/9, Full %d/9 -> %s', c.nsame, G.sign, G.nsame(1), G.nsame(2), yesno(G.rule1));
L{end+1} = sprintf('rule 2 (%.2f <= |mean k| <= %.2f and interval excludes 0): |mean k| = %.4f -> %s', c.kmin, c.kmax, abs(G.mean), yesno(G.rule2));
L{end+1} = sprintf('rule 3 (mean |kp| < %.2f): %.4f -> %s', c.kpmax, G.kp_meanabs, yesno(G.rule3));
L{end+1} = sprintf('|mean k| / expected = %.1f%%', 100*abs(G.mean)/theory);
if G.determined
    if G.s > 0, dirw = 'smaller'; else, dirw = 'larger'; end
    L{end+1} = sprintf('DECISION: sign determined; +f content is displaced toward %s row numbers; correction s = %+d', dirw, G.s);
else
    L{end+1} = 'DECISION: sign UNDETERMINED (at least one rule not met); steps 2-4 not run, no corrected result is reported';
end
L{end+1} = 'sensitivity, not part of the decision (same data):';
L{end+1} = sprintf('  with +-0.9 kHz bins: mean k %+.4f, 95%% interval [%+.4f, %+.4f], common sign %d/18, mean |kp| %.4f', G09.mean, G09.ci, sum(G09.nsame), G09.kp_meanabs);
L{end+1} = sprintf('  threshold 5 x border: mean k %+.4f, 95%% interval [%+.4f, %+.4f], common sign %d/18, mean |kp| %.4f', G5.mean, G5.ci, sum(G5.nsame), G5.kp_meanabs);

if ~G.determined
    write_lines(OUT_TXT, [L, {''}, RUN]);
    fid = fopen(OUT_TEX,'w');
    fprintf(fid,'%% GENERATED by %s; do not edit.\n%% The sign test gave "undetermined" (see binshift_results.txt), so no bin-shift macro is defined.\n', SCRIPT_NAME);
    fclose(fid);
    error('binshift:Undetermined', ['The pre-specified sign test is undetermined (rules 1/2/3: %s/%s/%s), so no corrected result ' ...
        'is computed. See %s. Do not change the settings or the rule to get a decision (specification, section 4).'], ...
        yesno(G.rule1), yesno(G.rule2), yesno(G.rule3), OUT_TXT);
end
S_SIGN = G.s;

%% ---- step 2: corrected reconstruction ---------------------------------------------------------------------
L{end+1} = '';
L{end+1} = '== Step 2: reconstruction ==';
if all(raw_ok)
    RUN{end+1} = sprintf('step 2 branch: RAW DATA (18 .dat files in %s)', rel(project.raw, project.root));
    t2 = tic;
    if isempty(recon0)
        RR = recon_all(project, files_pfa, files_full, [0 S_SIGN]);
        recon0 = RR(1);  reconS = RR(2);
    else
        reconS = recon_all(project, files_pfa, files_full, S_SIGN);
    end
    RUN{end+1} = sprintf('step 2 reconstruction and fitting time: %.0f s', toc(t2));
    % C1: s = 0 equals the tracked maps
    T0 = load(TRACKED_MAPS);
    nm = {'img4i','img4isos','T2MAP','T2MAPsos'};
    for i = 1:4
        d = max(abs(recon0.(nm{i})(:,:,:,[1 3]) - T0.(nm{i})(:,:,:,[1 3])),[],'all');
        RUN{end+1} = sprintf('regression: s = 0 %-8s vs data/T2MAP_and_img4i_native100.mat: max abs difference %g', nm{i}, d); %#ok<SAGROW>
        if d ~= 0
            write_lines(OUT_TXT, [L, {''}, RUN]);
            error('binshift:C1', ['The s = 0 reconstruction differs from the tracked %s (max abs difference %g), so the bin-shift path ' ...
                'is not the paper pipeline. Fix: compare binshift_dataSOS.m/binshift_reconstruct.m with code/dataSOS.m and code/MAP.m.'], nm{i}, d);
        end
    end
    d = max(abs(double(squeeze(recon0.bins(:,:,:,1,:,:))) - double(SB.bins)),[],'all');
    RUN{end+1} = sprintf('regression: s = 0 bin images (echo 1) vs data/binshift_bins_echo1.mat: max abs difference %g%s', d, ifelse(any(strcmp(written,BINS_FILE)),' (file written in this run)',''));
    if d ~= 0
        write_lines(OUT_TXT, [L, {''}, RUN]);
        error('binshift:BinsRegression','The reconstructed bin images differ from %s (max %g). Fix: find out why before using the derived file.', BINS_FILE, d);
    end
    if isfile(MAPS_FILE)
        D = load(MAPS_FILE);
        for i = 1:4
            d = max(abs(reconS.(nm{i})(:,:,:,[1 3]) - D.(nm{i})(:,:,:,[1 3])),[],'all');
            RUN{end+1} = sprintf('regression: corrected %-8s vs data/T2MAP_and_img4i_native100_binshift.mat: max abs difference %g', nm{i}, d); %#ok<SAGROW>
            if d ~= 0
                write_lines(OUT_TXT, [L, {''}, RUN]);
                error('binshift:MapsRegression','The corrected %s differs from %s (max %g). Fix: find out why before using the derived file.', nm{i}, MAPS_FILE, d);
            end
        end
        assert(D.binshift_s == S_SIGN,'binshift:MapsSign','%s holds s = %+d but the sign test gives %+d. Fix: delete it and rerun with raw data.',MAPS_FILE,D.binshift_s,S_SIGN);
    else
        save_maps(MAPS_FILE, reconS, files_pfa, files_full, S_SIGN, P.freq_hz);
        written{end+1} = MAPS_FILE;
        RUN{end+1} = 'data/T2MAP_and_img4i_native100_binshift.mat written in this run';
    end
    GA = binshift_sign_test(squeeze(reconS.bins(:,:,:,1,:,:)), P.freq_hz);
    GE = binshift_sign_test(squeeze(recon0.bins(:,:,:,2,:,:)), P.freq_hz);
    RUN{end+1} = sprintf('raw-data-only check, second centre echo (uncorrected): mean k %+.4f, 95%% interval [%+.4f, %+.4f], common sign %d/18, mean |kp| %.4f, determined %s', ...
        GE.mean, GE.ci, sum(GE.nsame), GE.kp_meanabs, yesno(GE.determined));
    RUN{end+1} = sprintf('raw-data-only check, corrected bin images (s = %+d): mean k %+.4f, 95%% interval [%+.4f, %+.4f] (near 0 if the sign is right; follows from the shift, not independent)', ...
        S_SIGN, GA.mean, GA.ci);
    L{end+1} = sprintf('corrected maps (s = %+d, shift applied to the readout k-space of every bin before the inverse FFT/POCS) reconstructed from raw data;', S_SIGN);
    L{end+1} = 'they equal data/T2MAP_and_img4i_native100_binshift.mat (checked when raw data are available).';
else
    miss = raw_names(~raw_ok);
    RUN{end+1} = sprintf('step 2 branch: DERIVED FILE. Raw data not available: %d of 18 .dat files missing in %s (first missing: %s).', numel(miss), rel(project.raw, project.root), miss{1});
    RUN{end+1} = sprintf(['  To reconstruct from raw data, place the 18 .dat files listed in this script (also in code/reconstruct_all.m) in %s ' ...
        'or set the environment variable VSMSI_RAW_DIR to their folder.'], rel(project.raw, project.root));
    fprintf('%s\n', RUN{end-1:end});
    if ~isfile(MAPS_FILE)
        error('binshift:NoMaps','Raw data are not available and the derived file %s is missing. Fix: restore it from the repository or provide the raw data in %s.', MAPS_FILE, project.raw);
    end
    D = load(MAPS_FILE, 'binshift_s');
    assert(D.binshift_s == S_SIGN,'binshift:MapsSign','%s holds s = %+d but the sign test gives %+d. Fix: rebuild it with raw data.',MAPS_FILE,D.binshift_s,S_SIGN);
    L{end+1} = sprintf('corrected maps (s = %+d, shift applied to the readout k-space of every bin before the inverse FFT/POCS) read from', S_SIGN);
    L{end+1} = 'data/T2MAP_and_img4i_native100_binshift.mat (raw data not available in this run).';
end

%% ---- step 3: statistics in temporary copies ---------------------------------------------------------------
st0 = binshift_run_statistics(project, TRACKED_MAPS, 'uncorrected', PAIRED_SCRIPT);
stS = binshift_run_statistics(project, MAPS_FILE, 'corrected', PAIRED_SCRIPT);

% Step 3b: keep the two FAR calibrations with the maps that produced them.
roi0 = binshift_run_roi_position(project, st0, TRACKED_MAPS);
roiS = binshift_run_roi_position(project, stS, MAPS_FILE);
roi_ref = fullfile(refdir,'numbers_roi_position.tex');
Rref = binshift_read_macros(roi_ref);
R0 = binshift_read_macros(roi0.tex);
RS = binshift_read_macros(roiS.tex);
roi_keys = keys(Rref);
same_roi_text = strcmp(binshift_sha256(roi_ref),binshift_sha256(roi0.tex));
assert(~isempty(roi_keys) && isequal(roi_keys,keys(R0)) && isequal(roi_keys,keys(RS)) && ...
    numel(roi_keys) == count(fileread(roi_ref),'\newcommand'), 'binshift:RoiNames', ...
    'ROI macro sets differ or are incomplete. Fix: compare both temporary files with %s and check binshift_read_macros.',roi_ref);
ndiff_roi = nnz(cellfun(@(k) ~strcmp(Rref(k),R0(k)),roi_keys));
assert(ndiff_roi == 0 && same_roi_text,'binshift:RoiRegression', ...
    'Tracked ROI regression failed (%d macros differ, identical text: %s). Fix: compare %s with %s, including line endings and FAR inputs.', ...
    ndiff_roi,yesno(same_roi_text),roi0.tex,roi_ref);
RUN{end+1} = sprintf('step 3 paired-test run times (%s, including its simulations): tracked maps %.0f s, corrected maps %.0f s', PAIRED_SCRIPT, st0.paired_seconds, stS.paired_seconds);
same_paired = cellfun(@(a,b) strcmp(strrep(fileread(a),char(13),''), strrep(fileread(b),char(13),'')), {st0.paired_tex, st0.paired_txt}, PAIRED_FILES);
[~, w0] = fileparts(st0.work);  [~, w1] = fileparts(stS.work);
RUN{end+1} = sprintf('step 3 statistics run times: tracked maps %.0f s, corrected maps %.0f s (temporary folders %s, %s in tempdir)', st0.seconds, stS.seconds, w0, w1);
Mref = binshift_read_macros(fullfile(refdir,'numbers.tex'));
M0 = binshift_read_macros(st0.numbers);
MS = binshift_read_macros(stS.numbers);
kr = keys(Mref);
ndiff0 = sum(cellfun(@(k) ~isKey(M0,k) || ~strcmp(M0(k),Mref(k)), kr)) + sum(~isKey(Mref,keys(M0)));
same_text = strcmp(strrep(fileread(st0.numbers),char(13),''), strrep(fileread(fullfile(refdir,'numbers.tex')),char(13),''));
hash1 = hash_list(watch_dirs, project.data, PAIRED_FILES);
[hash_ok, hash_msg] = compare_hashes(hash0, hash1, written, project.root);
L{end+1} = '';
L{end+1} = '== Step 3: statistics (unchanged code/statistics_analysis_final.m, temporary copies, outputs redirected) ==';
L{end+1} = sprintf('regression: run on the tracked maps vs the tracked numbers.tex: %d of %d macros differ; file text identical: %s', ndiff0, numel(kr), yesno(same_text));
nchg = 0;  nnt = 0;
for i = 1:numel(kr)
    if any(strcmp(kr{i},TIMING)), continue; end
    nnt = nnt + 1;
    if ~isKey(MS,kr{i}) || ~strcmp(MS(kr{i}),Mref(kr{i})), nchg = nchg + 1; end
end
L{end+1} = sprintf('corrected maps: %d of %d non-timing macros of numbers.tex change', nchg, nnt);
L{end+1} = sprintf('regression: unchanged %s run on the tracked maps (same archived draws and seeds) vs the tracked numbers_paired_tests.tex: identical %s; vs paired_tests_results.txt: identical %s', ...
    PAIRED_SCRIPT, yesno(same_paired(1)), yesno(same_paired(2)));
L{end+1} = sprintf('regression: tracked maps vs numbers_roi_position.tex: %d of %d macros differ; file text identical (byte for byte): %s', ...
    ndiff_roi,numel(roi_keys),yesno(same_roi_text));
L{end+1} = sprintf('regression: ROI input map SHA-256 and forward slopes match each temporary statistics run (PFA-SOS, Full-SOS): yes; uncorrected %s, corrected %s', ...
    mat2str(roi0.mfwd,17),mat2str(roiS.mfwd,17));
L{end+1} = sprintf('tracked results, figures and data/ map files unchanged by the run (SHA-256 before = after): %s', yesno(hash_ok));
RUN{end+1} = sprintf('hash check covered %d files: %s, data/*.mat, paired-test outputs', numel(hash0), strjoin(cellfun(@(d) rel(d, project.root), watch_dirs, 'UniformOutput', false),', '));
RUN = [RUN, hash_msg];
if ndiff0 ~= 0 || ~hash_ok || ~all(same_paired)
    write_lines(OUT_TXT, [L, {''}, RUN]);
    error('binshift:Regression', ['Step 3 regression failed (%d macros of the run on the tracked maps differ from the tracked numbers.tex; ' ...
        'tracked files unchanged: %s; paired tests reproduced: %s). Fix: read %s and find out why before using the corrected numbers.'], ndiff0, yesno(hash_ok), yesno(all(same_paired)), OUT_TXT);
end

%% ---- step 4: table and macros -----------------------------------------------------------------------------
src = {};
for q = {'PfaSos','FullSos','PfaMip','FullMip'}, src{end+1} = ['RmsOverall' q{1}]; end %#ok<SAGROW>
for q = {'PfaSos','FullSos','PfaMip','FullMip'}, src{end+1} = ['RmsOverallCommon' q{1}]; end %#ok<SAGROW>
src = [src, {'RmsNearPfaSos','RmsRemotePfaSos','RmsNearFullSos','RmsRemoteFullSos'}];
roiN = {'I','II','III','IV'};
for q = {'PfaSos','FullSos'}, for k = 1:4, src{end+1} = ['Slope' q{1} roiN{k}]; end, end %#ok<SAGROW>
for q = {'PfaSos','FullSos'}, for w = {'Pool','PoolTwo','PoolLo','PoolHi'}, src{end+1} = [w{1} q{1}]; end, end %#ok<SAGROW>
for q = {'PfaSos','FullSos','PfaMip','FullMip'}, src{end+1} = ['Cv' q{1}]; end %#ok<SAGROW>
src = [src, {'BaLoaPfa','BaLoaFull','DemPfa','DemLoPfa','DemHiPfa','DemFull','DemLoFull','DemHiFull'}];
% added 2026-12-17: ROI neighbourhood, LOOCV ranges, near-rod ROIs, far-to-near calibration, in-sample SD,
% paired PFA-Full difference.  Far*: inputs are the ROI means of the corrected 2DVSMSI maps, the unchanged GRE phase and
% the probe temperatures, so they are corrected results.  Prec* (repeated PFA scans, data/rev_2b_blocks.mat) are NOT
% exported: those scans were not reconstructed with the correction (see the note in the results file).
src = [src, {'NbrSosLtMipPfa','NbrSosLtMipFull','NbrRmsMedPfaSos','NbrRmsMedFullSos','NbrCvMedPfaSos','NbrCvMedFullSos', ...
    'NbrCvMedPfaMip','NbrCvMedFullMip','RmseMinSos','RmseMaxSos','RmseMinMip','RmseMaxMip','RmsePfaSosII','RmsePfaSosIII', ...
    'RmseFullSosII','RmseFullSosIII','FarRmsePfaFwdII','FarRmsePfaFwdIII','FarRmseFullFwdII','FarRmseFullFwdIII', ...
    'SdFitSosMin','SdFitSosMax','PairDiff','PairDiffLo','PairDiffHi'}];
MAC = struct('name',{},'val',{},'src',{});
MAC = addmac(MAC,'SignSlope',sprintf('%.3f',G.mean),'step 1: mean midpoint slope k over the fitted files, px/kHz');
MAC = addmac(MAC,'SignSlopeLo',sprintf('%.3f',G.ci(1)),'step 1: lower 95% t limit of mean k');
MAC = addmac(MAC,'SignSlopeHi',sprintf('%.3f',G.ci(2)),'step 1: upper 95% t limit of mean k');
MAC = addmac(MAC,'SignTheory',sprintf('%.3f',theory),'settings: expected |slope| = 1000 x samples x dwell, px/kHz');
MAC = addmac(MAC,'SignPctTheory',sprintf('%.0f',100*abs(G.mean)/theory),'step 1: |mean k| as % of the expected slope');
MAC = addmac(MAC,'SignNumFiles',sprintf('%d',numel(G.K)),'step 1: number of files (9 time points x PFA/Full)');
MAC = addmac(MAC,'SignNumFitted',sprintf('%d',G.n),'step 1: files fitted');
MAC = addmac(MAC,'SignNumSame',sprintf('%d',sum(G.nsame)),'step 1: files with k of the common sign (PFA + Full)');
MAC = addmac(MAC,'SignCtrl',sprintf('%.3f',G.kp_meanabs),'step 1: mean |kp| of the column (control) slopes, px/kHz');
MAC = addmac(MAC,'SignFminKhz',sprintf('%.1f',G.cfg.fmin_khz),'step 1: smallest |f| of the bins used, kHz');
MAC = addmac(MAC,'SignBinsMin',sprintf('%d',min(nb_fit)),'step 1: smallest number of bins used in a per-file fit');
MAC = addmac(MAC,'SignBinsMax',sprintf('%d',max(nb_fit)),'step 1: largest number of bins used in a per-file fit');
MAC = addmac(MAC,'SignNumEligible',sprintf('%d',n_elig),'step 1: number of bins satisfying |f| >= SignFminKhz');
MAC = addmac(MAC,'SignEchoMs',sprintf('%g',P.centre_echo_ms(1)),'settings: TE of the centre echo used by the sign test, ms (ctrech(1) x tesp)');
MAC = addmac(MAC,'SignS',sprintf('%+d',S_SIGN),'step 1: correction sign s applied in steps 2-4');
MAC = addmac(MAC,'BwPx',sprintf('%.0f',P.bw_px_hz),'settings: readout bandwidth per pixel, Hz');
MAC = addmac(MAC,'PxMm',sprintf('%.2f',px_mm),'settings: readout pixel size, mm');
MAC = addmac(MAC,'MaxBinKhz',sprintf('%.1f',fmax/1000),'settings: largest |bin offset|, kHz');
MAC = addmac(MAC,'MaxShiftPx',sprintf('%.1f',shift_max_px),'settings: shift of the outermost bin, px');
MAC = addmac(MAC,'MaxShiftMm',sprintf('%.1f',shift_max_mm),'settings: shift of the outermost bin, mm');
L{end+1} = '';
L{end+1} = '== Step 4: uncorrected (tracked numbers.tex of the paper) vs corrected (temporary run on the corrected maps) ==';
L{end+1} = sprintf('%-26s %-24s %-10s %-10s %s', 'macro', 'source macro', 'uncorr.', 'corrected', 'change');
for i = 1:numel(src)
    k = ['n' src{i}];
    if ~isKey(Mref,k) || ~isKey(MS,k)
        error('binshift:SourceMacro','Macro \\%s not found in the tracked or the corrected numbers.tex. Fix: update the macro list in binshift_sensitivity.m.',k);
    end
    u = Mref(k);  cv = MS(k);
    pdot = strfind(cv,'.');  if isempty(pdot), dec = 0; else, dec = numel(cv) - pdot; end
    MAC = addmac(MAC,src{i},cv,sprintf('corrected \\%s (step 4 table)',k));
    L{end+1} = sprintf('%-26s %-24s %-10s %-10s %+.*f', ['nBs' src{i}], k, u, cv, dec, str2double(cv)-str2double(u)); %#ok<SAGROW>
end
% paired cluster-bootstrap tests on the corrected maps (unchanged paired-test script, temporary copy)
Pref = binshift_read_macros(PAIRED_FILES{1});  PS = binshift_read_macros(stS.paired_tex);
psrc = {'TestPairPrel','TestCvDiffPFA','TestCvDiffLoPFA','TestCvDiffHiPFA','TestCvPrelPFA','TestCvDiffFull','TestCvDiffLoFull','TestCvDiffHiFull','TestCvPrelFull'};
for i = 1:numel(psrc)
    k = ['n' psrc{i}];
    if ~isKey(Pref,k) || ~isKey(PS,k)
        error('binshift:SourceMacro','Macro \\%s not found in the tracked or the corrected numbers_paired_tests.tex. Fix: update the list in binshift_sensitivity.m.',k);
    end
    u = Pref(k);  cv = PS(k);
    MAC = addmac(MAC,psrc{i},cv,sprintf('corrected \\%s (step 4 table, paired tests)',k));
    if any(cv == '<' | cv == '='), chg = ''; else
        pdot = strfind(cv,'.');  if isempty(pdot), dec = 0; else, dec = numel(cv) - pdot; end
        chg = sprintf('%+.*f', dec, str2double(cv)-str2double(u));
    end
    L{end+1} = sprintf('%-26s %-24s %-10s %-10s %s', ['nBs' psrc{i}], k, u, cv, chg); %#ok<SAGROW>
end
L{end+1} = 'paired-test P values at full precision, P = min(1, 2 min((n<=0 + 1)/(B+1), (n>=0 + 1)/(B+1))) from the counts in paired_tests_results.txt:';
pu = paired_p(PAIRED_FILES{2});  pc = paired_p(stS.paired_txt);
for i = 1:numel(pu)
    L{end+1} = sprintf('  %-40s uncorrected P = %.8f (B %d; %d <= 0, %d >= 0)   corrected P = %.8f (B %d; %d <= 0, %d >= 0)', ...
        pu(i).name, pu(i).p, pu(i).B, pu(i).nle, pu(i).nge, pc(i).p, pc(i).B, pc(i).nle, pc(i).nge); %#ok<SAGROW>
end
L{end+1} = sprintf('  corrected PFA MIP-minus-SOS CV test significant at 0.05: %s', yesno(pc(2).p < 0.05));
L{end+1} = 'notes on inputs:';
L{end+1} = '  Far* (far-to-near calibration): ROI means of the corrected 2DVSMSI maps, unchanged GRE phase and probe temperatures -> corrected, exported.';
L{end+1} = '  Prec*/BlockOne* (repeated PFA scans, data/rev_2b_blocks.mat from rev_2b_precision.m): those scans were NOT reconstructed with the';
L{end+1} = sprintf('    correction (only the conversion slope changes), so they are not exported; e.g. PrecSd %s -> %s in the corrected run.', Mref('nPrecSd'), MS('nPrecSd'));
L{end+1} = 'analyses NOT recomputed by this script (their macro files are not regenerated):';
L{end+1} = '  numbers_snr.tex      rev_pseudoreplica.m / rev_pseudoreplica_analysis.m / rev_write_dependence_summary.m: pseudo-replicas reconstructed';
L{end+1} = '                       from raw data with the uncorrected pipeline and the tracked maps -> depends on the 2DVSMSI reconstruction, not corrected.';
L{end+1} = '  numbers_gre_residual.tex  rev_gre_timepoint_residual.m: GRE phase and the GRE coefficients ALPHA_PAPER only -> no 2DVSMSI input.';
L{end+1} = '  numbers_gre_sensitivity.tex  rev_gre_calibration_sensitivity.m: GRE phase, ROIs and probe temperatures only -> no 2DVSMSI input.';
ag = {'nAlphaGreI','nAlphaGreII','nAlphaGreIII','nAlphaGreIV'};
L{end+1} = sprintf('  check: GRE coefficients AlphaGreI-IV identical in the corrected run: %s', yesno(all(cellfun(@(k) strcmp(Mref(k),MS(k)), ag))));
% largest changes of the per-ROI SOS slopes and LOOCV RMSE, from the full-precision values
Fr = load(fullfile(refdir,'statistics_results_final.mat'),'m2_p_sos','m2_f_sos','loocv_rmse','M');
Fc = load(stS.matfile,'m2_p_sos','m2_f_sos','loocv_rmse','M');
L{end+1} = 'per-ROI SOS values at full precision (uncorrected -> corrected, change):';
vk = {'PfaSos','FullSos'};  vw = {'Pfa','Full'};
for v = 1:2
    slr = Fr.(sprintf('m2_%s_sos',lower(vw{v}(1))));  slc = Fc.(sprintf('m2_%s_sos',lower(vw{v}(1))));
    rr = rmse_row(Fr, vk{v});  rc = rmse_row(Fc, vk{v});
    for k = 1:4   % the full-precision values must print as the macros
        assert(strcmp(sprintf('%.3f',slr(k)),Mref(['nSlope' vk{v} roiN{k}])) && strcmp(sprintf('%.3f',slc(k)),MS(['nSlope' vk{v} roiN{k}])) && ...
               strcmp(sprintf('%.2f',rr(k)),Mref(['nRmse' vk{v} roiN{k}])) && strcmp(sprintf('%.2f',rc(k)),MS(['nRmse' vk{v} roiN{k}])), ...
            'binshift:Fields','statistics_results_final.mat fields do not match the macros for %s ROI %s. Fix: check m2_*_sos / loocv_rmse.',vk{v},roiN{k});
        L{end+1} = sprintf('  %-7s ROI %-3s slope %.5f -> %.5f (%+.5f) ms/degC;  LOOCV RMSE %.4f -> %.4f (%+.4f) degC', ...
            vk{v}, roiN{k}, slr(k), slc(k), slc(k)-slr(k), rr(k), rc(k), rc(k)-rr(k)); %#ok<SAGROW>
    end
    [ds, is] = max(abs(slc(:)-slr(:)));  [dr, ir] = max(abs(rc(:)-rr(:)));
    MAC = addmac(MAC,['SlopeChangeMax' vw{v}],sprintf('%.3f',ds),sprintf('step 4: largest |change| of a per-ROI %s slope, ms/degC (full precision)',vk{v}));
    MAC = addmac(MAC,['SlopeChangeRoi' vw{v}],roiN{is},sprintf('step 4: ROI of that slope change (%s)',vk{v}));
    MAC = addmac(MAC,['RmseChangeMax' vw{v}],sprintf('%.2f',dr),sprintf('step 4: largest |change| of a per-ROI %s LOOCV RMSE, degC (full precision)',vk{v}));
    MAC = addmac(MAC,['RmseChangeRoi' vw{v}],roiN{ir},sprintf('step 4: ROI of that RMSE change (%s)',vk{v}));
end
L{end+1} = '';
L{end+1} = '== Near-rod ROI-position sensitivity (rev_roi_position_sensitivity.m, numbers_roi_position.tex) ==';
L{end+1} = 'Each run uses its own T2MAPsos and FAR. Identical compares the formatted values, including -- for empty groups.';
L{end+1} = sprintf('%-38s %-36s %-12s %-12s %s','macro','source macro','uncorrected','corrected','identical');
for i = 1:numel(roi_keys)
    k = roi_keys{i};  u = R0(k);  cv = RS(k);
    identical = strcmp(u,cv);
    if startsWith(k,{'nRoi','nGre','nRposNum','nRposMedGre'})
        assert(identical,'binshift:RoiInvariant', ...
            'Map-independent macro %s changed. Fix: check the geometry, candidate groups and GRE inputs in both copies.',k);
    end
    MAC = addmac(MAC,k(2:end),cv,sprintf('corrected \\%s (numbers_roi_position.tex)',k));
    L{end+1} = sprintf('%-38s %-36s %-12s %-12s %s',MAC(end).name,k,u,cv,yesno(identical)); %#ok<SAGROW>
end
% Compare before opening the existing file for writing.
for key = keys(previous)
    k = key{1};  hit = strcmp({MAC.name},k);
    assert(any(hit) && strcmp(MAC(hit).val,previous(k)),'binshift:PreviousMacro', ...
        'Existing macro %s missing or changed. Fix: check the source and formatting against %s before regenerating.',k,OUT_TEX);
end
RUN{end+1} = sprintf('regression: all %d pre-existing numbers_binshift.tex macro names and values unchanged: yes',previous.Count);
L{end+1} = '';
L{end+1} = '== Macros written to numbers_binshift.tex (name = value  <- source) ==';
for i = 1:numel(MAC)
    L{end+1} = sprintf('%s = %s  <- %s', MAC(i).name, MAC(i).val, MAC(i).src); %#ok<SAGROW>
end

fid = fopen(OUT_TEX,'w');
for tries = 1:5, if fid > 0, break; end, pause(1); fid = fopen(OUT_TEX,'w'); end
assert(fid > 0,'binshift:Fopen','Cannot open %s. Fix: close the file or wait for the sync client.',OUT_TEX);
fprintf(fid,'%% GENERATED by %s; do not edit.\n', SCRIPT_NAME);
fprintf(fid,'%% Bin-shift sensitivity analysis: sign test (Sign*), sequence constants (BwPx, PxMm, MaxBinKhz, MaxShiftPx/Mm),\n');
fprintf(fid,'%% results with the per-bin readout shift corrected (nBs + name of the original statistics, paired-test or ROI-position macro), and the largest\n');
fprintf(fid,'%% per-ROI SOS changes (SlopeChangeMax/Roi, RmseChangeMax/Roi).  Every value is listed in binshift_results.txt.\n');
for i = 1:numel(MAC)
    fprintf(fid,'\\newcommand{\\%s}{%s}\n', MAC(i).name, MAC(i).val);
end
fclose(fid);
RUN = [{sprintf('run: %s, MATLAB %s', datestr(now,'yyyy-mm-dd HH:MM'), version)}, RUN];
RUN{end+1} = sprintf('total run time: %.0f s', toc(T_START));
for i = 1:numel(written)
    dd = dir(written{i});
    RUN{end+1} = sprintf('derived file written: %s (%.2f MB)', rel(written{i}, project.root), dd.bytes/2^20); %#ok<SAGROW>
end
for f = {BINS_FILE, MAPS_FILE}
    dd = dir(f{1});  RUN{end+1} = sprintf('derived file size: %s %.2f MB', rel(f{1}, project.root), dd.bytes/2^20); %#ok<SAGROW>
end
write_lines(OUT_TXT, [L, {'', '== Run (lines below depend on the run: date, raw or derived branch, timings, paths) =='}, RUN]);
fprintf('%s\n', L{:});  fprintf('%s\n', RUN{:});
fprintf('wrote %s\nwrote %s\n', OUT_TXT, OUT_TEX);

%% ==========================================================================================================
function R = recon_all(project, files_pfa, files_full, svals)
% All 9 time points x [PFA Full] for each s in svals, in the structure of T2MAP_and_img4i_native100.mat
% (4th index 1 = PFA, 3 = Full, 2 unused), as code/reconstruct_all.m Part A.
addpath(project.mapvbvd);
N = 100;  num = numel(files_pfa);  ns = numel(svals);
R = struct('s',num2cell(svals),'T2MAP',[],'T2MAPsos',[],'img4i',[],'img4isos',[],'fit_seconds',[],'bins',[]);
for i = 1:ns
    R(i).T2MAP = zeros(N,N,num,3);  R(i).T2MAPsos = zeros(N,N,num,3);  R(i).img4i = zeros(N,N,num,3);  R(i).img4isos = zeros(N,N,num,3);
    R(i).fit_seconds = zeros(num,2,2);  R(i).bins = zeros(N,N,12,2,num,2,'single');
end
pffs = [0.6 1];  slot = [1 3];  fl = {files_pfa, files_full};
for t = 1:num
    t0 = tic;
    for v = 1:2
        X = binshift_reconstruct(fullfile(project.raw, fl{v}{t}), pffs(v), svals);
        for i = 1:ns
            R(i).img4i(:,:,t,slot(v)) = X(i).img4i;     R(i).img4isos(:,:,t,slot(v)) = X(i).img4isos;
            R(i).T2MAP(:,:,t,slot(v)) = X(i).T2MAP;     R(i).T2MAPsos(:,:,t,slot(v)) = X(i).T2MAPsos;
            R(i).fit_seconds(t,v,:) = X(i).fit_seconds; R(i).bins(:,:,:,:,t,v) = X(i).bins;
        end
    end
    fprintf('  reconstruction s = %s, time point %d/%d done in %.0f s\n', mat2str(svals), t, num, toc(t0));
end
end

function save_maps(file, R, files_pfa, files_full, s, freq_hz)
% Corrected maps in the structure of data/T2MAP_and_img4i_native100.mat, plus the shift metadata.
reconstruction_frame = 'centered-fft-v1';  T2MAP = R.T2MAP;  T2MAPsos = R.T2MAPsos;  img4i = R.img4i;  img4isos = R.img4isos;
num = size(T2MAP,3);  fit_seconds = R.fit_seconds;  binshift_s = s;  binshift_method = 'kspace';  binshift_freq_hz = freq_hz;
save(file,'reconstruction_frame','T2MAP','T2MAPsos','img4i','img4isos','num','fit_seconds','files_pfa','files_full', ...
    'binshift_s','binshift_method','binshift_freq_hz','-v7.3');
end

function r = rmse_row(F, key)
% Row of loocv_rmse that holds the per-ROI LOOCV RMSE of `key` (identified through the saved macro list M).
names = {F.M.name};  vals = {F.M.val};  r = [];
for m = 1:size(F.loocv_rmse,1)
    ok = true;
    for k = 1:4
        j = strcmp(names, ['Rmse' key roman(k)]);
        if ~any(j) || ~strcmp(sprintf('%.2f',F.loocv_rmse(m,k)), vals{j}), ok = false; break; end
    end
    if ok, assert(isempty(r),'binshift:RmseRow','Two rows of loocv_rmse match %s. Fix: identify the row by its configuration.',key); r = F.loocv_rmse(m,:); end
end
assert(~isempty(r),'binshift:RmseRow','No row of loocv_rmse matches the Rmse%s macros. Fix: check statistics_results_final.mat.',key);
end

function s = roman(k), r = {'I','II','III','IV'}; s = r{k}; end

function P = paired_p(file)
% The three tests of paired_tests_results.txt: name, B and the counts, and P recomputed from the counts.
txt = splitlines(fileread(file));  P = struct('name',{},'p',{},'B',{},'nle',{},'nge',{});
for i = 1:numel(txt)
    t = regexp(txt{i},'^(T\d\s+\S+).*\((\d+) valid draws; (\d+) <= 0, (\d+) >= 0\)','tokens','once');
    if isempty(t), continue; end
    B = str2double(t{2});  nle = str2double(t{3});  nge = str2double(t{4});
    P(end+1) = struct('name',strtrim(t{1}),'p',min(1, 2*min((nle+1)/(B+1), (nge+1)/(B+1))),'B',B,'nle',nle,'nge',nge); %#ok<AGROW>
end
assert(numel(P) == 3,'binshift:Paired','Expected 3 tests in %s, found %d. Fix: check the paired-test output format.',file,numel(P));
end

function H = hash_list(dirs, data, files)
maps = dir(fullfile(data,'*.mat'));
files = [files, fullfile(data,{maps.name})];
H = struct('file',{},'hash',{});
for i = 1:numel(dirs)
    d = dir(fullfile(dirs{i},'**','*'));
    for j = 1:numel(d)
        if d(j).isdir, continue; end
        f = fullfile(d(j).folder,d(j).name);  H(end+1) = struct('file',f,'hash',binshift_sha256(f)); %#ok<AGROW>
    end
end
for i = 1:numel(files)
    if isfile(files{i}) && ~any(strcmp({H.file}, files{i})), H(end+1) = struct('file',files{i},'hash',binshift_sha256(files{i})); end %#ok<AGROW>
end
end

function [ok, msg] = compare_hashes(H0, H1, written, root)
ok = true;  msg = {};
f1 = {H1.file};
for i = 1:numel(H0)
    j = strcmp(f1, H0(i).file);
    if ~any(j), ok = false; msg{end+1} = ['hash check: file disappeared: ' rel(H0(i).file, root)]; continue; end %#ok<AGROW>
    if ~strcmp(H1(j).hash, H0(i).hash), ok = false; msg{end+1} = ['hash check: file CHANGED: ' rel(H0(i).file, root)]; end %#ok<AGROW>
end
f0 = {H0.file};
for i = 1:numel(H1)
    if ~any(strcmp(f0, H1(i).file)) && ~any(strcmp(written, H1(i).file))
        ok = false;  msg{end+1} = ['hash check: new file in a tracked folder: ' rel(H1(i).file, root)]; %#ok<AGROW>
    end
end
for i = 1:numel(H0)
    if contains(H0(i).file,'T2MAP_and_img4i_native100') || endsWith(H0(i).file,'numbers_roi_position.tex') || endsWith(H0(i).file,'numbers.tex') || endsWith(H0(i).file,'numbers_paired_tests.tex')
        j = strcmp(f1, H0(i).file);
        msg{end+1} = sprintf('sha256 %s %s (same after the run: %s)', H0(i).hash, rel(H0(i).file, root), yesno(any(j) && strcmp(H1(j).hash, H0(i).hash))); %#ok<AGROW>
    end
end
end

function MAC = addmac(MAC, name, val, src)
name = ['nBs' name];
assert(~isempty(regexp(name,'^n[A-Za-z]+$','once')),'binshift:MacroName','Macro name %s must be letters only. Fix: spell digits out.',name);
assert(~any(strcmp({MAC.name},name)),'binshift:MacroDup','Duplicate macro %s. Fix: check the source macro lists for collisions.',name);
assert(~isempty(val) && ~any(strcmpi(val,{'NaN','Inf','-Inf'})),'binshift:MacroVal','Macro %s has no finite value. Fix: check its source.',name);
MAC(end+1) = struct('name',name,'val',val,'src',src);
end

function write_lines(file, lines)
fid = fopen(file,'w');
for tries = 1:5, if fid > 0, break; end, pause(1); fid = fopen(file,'w'); end
assert(fid > 0,'binshift:Fopen','Cannot open %s. Fix: close the file or wait for the sync client.',file);
fprintf(fid,'%s\n',lines{:});
fclose(fid);
end

function s = yesno(c), if c, s = 'yes'; else, s = 'NO'; end, end

function p = rel(p, root)
% Path relative to the repository root (forward slashes) when inside it; other paths unchanged.
if startsWith(p, [root filesep]), p = strrep(p(numel(root)+2:end), '\', '/'); elseif strcmp(p, root), p = '.'; end
end
function s = ifelse(c,a,b), if c, s = a; else, s = b; end, end
