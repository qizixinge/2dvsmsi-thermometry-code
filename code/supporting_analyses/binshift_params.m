function P = binshift_params(seqdir)
%BINSHIFT_PARAMS  Bin centre frequencies and readout sampling of the 2DVSMSI sequences (bin-shift analysis).
%   P = binshift_params()        documented values (used inside the reconstruction)
%   P = binshift_params(seqdir)  the same, checked against the [RF] and [ADC] sections of the two scanned
%                                sequence files in seqdir; the function stops if they disagree.
% Values (verified 2026-12-13 from sequence/writemy4TE1b_100_SHARE_full.seq and writemy4TE1b_100_SHARE_pocs06.seq):
%   excitation pulses ([RF] rows with amplitude 468.666 Hz) in order of first use = acquisition order of the bin
%   loop, s = [5,3,1,11,9,7,4,2,0,10,6,8], freq = 0.72*250000 Hz/m*5 mm*(s-6) = 900*(s-6) Hz;
%   [ADC] "1 100 5200 10 0 0": 100 samples, dwell 5200 ns, frequency offset 0 (the bins are not demodulated).
% The raw lines are ordered echo (13) fastest, then bin (12), then shot, so reconstruction bin index bi has the
% centre frequency P.freq_hz(bi).  Readout = image rows = dimension 2 of the imageset in binshift_dataSOS.
% Part of code/supporting_analyses/binshift_sensitivity.m (created 2026-12-13, moved into the repository 2026-12-17).
P.freq_hz  = [-900 -2700 -4500 4500 2700 900 -1800 -3600 -5400 3600 0 1800];
P.dwell_s  = 5.2e-6;
P.nsamp    = 100;
P.seq_checked = {};
if nargin >= 1 && ~isempty(seqdir)
    names = {'writemy4TE1b_100_SHARE_full.seq','writemy4TE1b_100_SHARE_pocs06.seq'};
    for i = 1:numel(names)
        f = fullfile(seqdir,names{i});
        if ~isfile(f), error('binshift:Seq','Sequence file not found: %s. Fix: run from a complete checkout (sequence/ folder).',f); end
        [fr, ns, dw, fo] = read_seq(f);
        if ~isequal(fr, P.freq_hz) || ns ~= P.nsamp || abs(dw - P.dwell_s) > 1e-12 || fo ~= 0
            error('binshift:SeqMismatch',['%s: excitation frequencies %s Hz, %d samples, dwell %g s, ADC frequency offset %g Hz ' ...
                'do not match the documented values. Fix: update binshift_params.m only after checking the sequence.'],names{i},mat2str(fr),ns,dw,fo);
        end
        P.seq_checked{end+1} = names{i};
    end
end
P.bw_px_hz = 1/(P.nsamp*P.dwell_s);      % Hz per pixel along the readout (1923.08)
P.readout_dim_imageset = 2;              % imageset is channel x readout x PE x bin x echo
end

function [fr, ns, dw, fo] = read_seq(f)
% Excitation frequencies (in RF id order) and the single ADC event of a Pulseq v1.4 file.
txt = splitlines(fileread(f));
sec = '';  fr = [];  ns = NaN;  dw = NaN;  fo = NaN;
for i = 1:numel(txt)
    L = strtrim(txt{i});
    if isempty(L) || L(1) == '#', continue; end
    if L(1) == '[', sec = L; continue; end
    v = sscanf(L,'%f')';
    switch sec
        case '[RF]'    % id amp mag_id phase_id time_shape_id delay freq phase
            if numel(v) >= 8 && abs(v(2) - 468.666) < 1e-3, fr(end+1) = v(7); end %#ok<AGROW>
        case '[ADC]'   % id num dwell(ns) delay freq phase
            if numel(v) >= 6, ns = v(2); dw = v(3)*1e-9; fo = v(5); end
    end
end
end
