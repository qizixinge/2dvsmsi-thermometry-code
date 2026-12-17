function R = binshift_reconstruct(rawfile, pff, svals) %#ok<INUSL> rawfile is read inside evalc
%BINSHIFT_RECONSTRUCT  One raw 2DVSMSI acquisition, reconstructed and fitted as code/MAP.m, for several shift signs.
%   R = binshift_reconstruct(rawfile, pff, svals)
%   rawfile  Siemens .dat file;  pff 0.6 (PFA, POCS) or 1 (Full);  svals vector of shift signs (0, +1, -1).
%   R(i) for svals(i): img4i, img4isos (first fitted echo, 16 ms), T2MAP (MIP), T2MAPsos (SOS), fit_seconds
%   [MIP SOS], bins (single, coil-combined magnitude of the 12 bins, centre echoes 1-2 = 8/16 ms, 100x100x12x2).
% Steps and parameters as code/MAP.m (necho 10, 12 bins, nsa 1, filt 0, POCS 30 iterations inside the bin
% reconstruction, RDNLS on echoes [1 2 3] of the three echoes after the first, tesp 8 ms, T2approx 60 ms);
% code/RDNLS.m is called unchanged.  The only difference from MAP.m is the per-bin shift of binshift_dataSOS
% ('kspace' method); both MIP and SOS come from the same bin images (dataprocessing.m and dataSOS.m compute the
% same imageset).  The raw file is read once for all svals.
% Part of code/supporting_analyses/binshift_sensitivity.m (2026-12-17).
NECHO = 10;  NBINS = 12;  nsa = 1;
twx = [];  [~] = evalc('twx = mapVBVD(rawfile);');      % reader output suppressed
raw = twx{end}.image();
R = struct('s',{},'img4i',{},'img4isos',{},'T2MAP',{},'T2MAPsos',{},'fit_seconds',{},'bins',{});
for i = 1:numel(svals)
    [sos, mip, mag] = binshift_dataSOS(raw, NECHO, nsa, NBINS, pff, svals(i), 'kspace');
    mip(:,:,1) = [];  sos(:,:,1) = [];
    t = tic;  T2m = RDNLS(mip,[1 2 3],8,60);  tm = toc(t);
    t = tic;  T2s = RDNLS(sos,[1 2 3],8,60);  ts = toc(t);
    R(i).s = svals(i);
    R(i).img4i = mip(:,:,1);  R(i).img4isos = sos(:,:,1);
    R(i).T2MAP = T2m;  R(i).T2MAPsos = T2s;  R(i).fit_seconds = [tm ts];
    R(i).bins = single(mag(:,:,:,1:2));
end
end
