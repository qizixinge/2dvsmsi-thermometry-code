% Purpose: generate manuscript-analysis inputs by reconstructing 18 raw 2DVSMSI files on the native 100x100 grid and importing nine GRE phase DICOM images.
%% reconstruct_all.m
% Single entry point for producing the raw inputs of the manuscript analysis.
% It replaces newexperiments_xulie.m (hand-written per-dataset blocks with
% manual ROI offsets) and rerun_native_100.m (2DVSMSI only).
%
% PART A  2DVSMSI: 9 time points x {PFA, Full} -> MIP and SOS T2 maps on the
%         NATIVE 100x100 grid.  No interpolation.  Writes
%         a separate validation copy under VSMSI_REV_DIR.
% PART B  PRF/GRE : 9 phase DICOMs (acquisitions 1-9) -> phaseMAPr (128x128x9, radians), plus the
%         GRE magnitude image (series 0016 = acquisition 2; no other GRE magnitude exists).  Validates the archived GRE arrays.
%
% ROI coordinates and probe temperatures live in ROI_and_tempr_resolved.mat
% and are NOT touched here; nothing in this file adds a manual offset.
%
% 2026-11-05: acquisition 1 added (time points 1-9 = acquisitions 1-9).
% Part A also stores fit_seconds (time point x [PFA Full] x [MIP SOS]), the
% RDNLS fitting times measured in binshift_reconstruct.
%
% Runtime: ~10-20 min for Part A (POCS on 9 PFA datasets).  Part B is seconds.
% Set RUN_A / RUN_B below to skip a part whose output already exists.
%
% Created 2026-09-03 (merges rerun_native_100.m + the DICOM block of
% newexperiments_xulie.m, per plan section 5.3).

clear; close all;
project = project_paths();
cd(project.code);
addpath(project.mapvbvd);

RUN_A = true;    % 2DVSMSI reconstruction + T2 fitting
RUN_B = true;    % PRF phase DICOM loading
% Part B needs no raw .dat files: set the environment variable VSMSI_PART_B_ONLY=1 to skip Part A.
if strcmp(getenv('VSMSI_PART_B_ONLY'),'1'), RUN_A = false; end

num = 9;                         % time points, cooling order = acquisitions 1-9
N   = 100;                       % native acquisition matrix
NECHO = 10;  NBINS = 12;         % echoes per bin, spectral bins

%% ========================================================================
%  PART A  2DVSMSI at native 100x100
%% ========================================================================
if RUN_A
    % PFA (pff = 0.6) and Full (pff = 1) file pairs, in cooling order
    % Acquisitions 1-9 of the session (acquisition 1 = MID00570/00572).
    files_pfa  = {'meas_MID00570_FID02828_pulseq.dat','meas_MID00576_FID02834_pulseq.dat','meas_MID00582_FID02840_pulseq.dat', ...
                  'meas_MID00588_FID02846_pulseq.dat','meas_MID00594_FID02852_pulseq.dat', ...
                  'meas_MID00600_FID02858_pulseq.dat','meas_MID00606_FID02864_pulseq.dat', ...
                  'meas_MID00612_FID02870_pulseq.dat','meas_MID00618_FID02876_pulseq.dat'};
    files_full = {'meas_MID00572_FID02830_pulseq.dat','meas_MID00578_FID02836_pulseq.dat','meas_MID00584_FID02842_pulseq.dat', ...
                  'meas_MID00590_FID02848_pulseq.dat','meas_MID00596_FID02854_pulseq.dat', ...
                  'meas_MID00602_FID02860_pulseq.dat','meas_MID00608_FID02866_pulseq.dat', ...
                  'meas_MID00614_FID02872_pulseq.dat','meas_MID00620_FID02878_pulseq.dat'};

    % 4th index: 1 = PFA, 3 = Full (index 2 unused, kept for compatibility
    % with the older 3-variant layout that downstream scripts expect)
    T2MAP    = zeros(N,N,num,3);
    T2MAPsos = zeros(N,N,num,3);
    img4i    = zeros(N,N,num,3);
    img4isos = zeros(N,N,num,3);
    fit_seconds = zeros(num,2,2);    % time point x [PFA Full] x [MIP SOS]

    v = project.variant;
    if ~isfolder(v.cache), mkdir(v.cache); end
    for t = 1:num
        for a = 1:2
            names = {files_pfa{t},files_full{t}};
            rawfile = fullfile(project.raw,names{a});
            pff = [0.6 1];
            chunk = fullfile(v.cache,sprintf('acq_%d_%d.mat',t,a));
            assert(isfile(rawfile),'Missing %s. Put the 18 .dat files in data/ or set VSMSI_RAW_DIR.',rawfile);
            raw_hash = binshift_sha256(rawfile);
            if isfile(chunk)
                z=load(chunk);
                assert(strcmp(z.raw_hash,raw_hash) && z.r.s==v.s,'Use a fresh VSMSI_REV_DIR for changed inputs.');
                r=z.r;
            else
                r=binshift_reconstruct(rawfile,pff(a),v.s);
                r=rmfield(r,'bins');
                save(chunk,'r','raw_hash');
            end
            j = 2*a-1;
            fit_seconds(t,a,:)=r.fit_seconds;
            img4i(:,:,t,j)=r.img4i; img4isos(:,:,t,j)=r.img4isos;
            T2MAP(:,:,t,j)=r.T2MAP; T2MAPsos(:,:,t,j)=r.T2MAPsos;
            fprintf('%s TP%d method %d done %s\n',v.variant,t,a,datestr(now,31));
        end
    end
    reconstruction_frame='centered-fft-v1';
    output=fullfile(fileparts(v.cache),[v.variant '.mat']);
    fields={'reconstruction_frame','T2MAP','T2MAPsos','img4i','img4isos','num','fit_seconds','files_pfa','files_full'};
    if v.s
        P=binshift_params(fullfile(project.root,'sequence'));
        binshift_freq_hz=P.freq_hz; binshift_method='kspace'; binshift_s=v.s;
        fields=[fields {'binshift_freq_hz','binshift_method','binshift_s'}];
    end
    save(output,fields{:},'-v7.3');
    original=load(v.map);
    for key=setdiff(fields,{'fit_seconds'})
        assert(isequal(original.(key{1}),eval(key{1})),'Reconstruction mismatch in %s. Check raw files and empty-cache replay.',key{1});
    end
    fprintf('PASS %s: all archived arrays except fit_seconds identical\n',output);
end

if RUN_B
    % Phase DICOMs in cooling order (series 0015, 0017, 0019, ..., 0031; acquisitions 1-9).
    % The scanner stores phase as a 12-bit unsigned integer; the DICOM header gives the fixed rescale
    %   value = RescaleSlope*stored + RescaleIntercept  (observed: slope 2, intercept -4096, so value in [-4096, 4094])
    % and phase = value/4096*pi, in [-pi, pi).  Slope and intercept are read from every file and asserted (2, -4096);
    % each frame uses the same fixed mapping (before 2026-11-10 each frame was scaled by its own maximum).
    dicom_phase = { ...
      'GRE_series0015_phase.IMA', ...
      'GRE_series0017_phase.IMA', ...
      'GRE_series0019_phase.IMA', ...
      'GRE_series0021_phase.IMA', ...
      'GRE_series0023_phase.IMA', ...
      'GRE_series0025_phase.IMA', ...
      'GRE_series0027_phase.IMA', ...
      'GRE_series0029_phase.IMA', ...
      'GRE_series0031_phase.IMA'};
    % Magnitude of the GRE scan of acquisition 2 (phase series 0017).  No GRE
    % magnitude exists for the other acquisitions (series 0018, 0020, ... and the
    % acquisition-1 magnitude were not exported), so every GRE magnitude-based
    % quantity (display threshold, SNR, figure) uses this single image.
    dicom_mag = 'GRE_series0016_magnitude.IMA';

    fprintf('--- Part B: PRF phase maps ---\n');
    assert(numel(dicom_phase)==num,'reconstruct_all:Count','Expected %d phase DICOMs.',num);
    phaseMAPr = zeros(128,128,num);
    for t = 1:num
        fn = fullfile(project.data,dicom_phase{t});
        hd = dicominfo(fn);
        assert(hd.RescaleSlope == 2 && hd.RescaleIntercept == -4096, 'reconstruct_all:Rescale', ...
            'Unexpected DICOM rescale (slope %g, intercept %g) in %s. Fix: check the phase scaling before reusing the code.', ...
            hd.RescaleSlope, hd.RescaleIntercept, dicom_phase{t});
        stored = double(dicomread(fn));
        value  = hd.RescaleSlope*stored + hd.RescaleIntercept;      % [-4096, 4094]
        phaseMAPr(:,:,t) = value/4096*pi;                           % radians, [-pi, pi)
    end
    magmap = dicomread(fullfile(project.data,dicom_mag));
    gre=load(fullfile(project.data,'phaseMAPr_and_magmap.mat'));
    assert(isequal(phaseMAPr,gre.phaseMAPr) && isequal(magmap,gre.magmap),'Check DICOM series and phase scaling.');
    disp('PASS archived GRE arrays');
end
