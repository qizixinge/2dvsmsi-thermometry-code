function binshift_opposite(s, work)
%BINSHIFT_OPPOSITE Rebuild one sign from raw data into a new scratch folder.
% Run from the repository root with code and code/supporting_analyses on path.
% This entry point never updates the archived maps or manuscript results.
assert(isscalar(s) && ismember(s,[-1 0 1]),'Choose s = -1, 0 or +1.');
assert(~isfolder(work) && ~isfile(work),'Use a new scratch folder for each run.');
mkdir(work);
[ok,info] = fileattrib(work);
assert(ok,'Check the scratch folder permissions.');
work = info.Name;
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
raw = getenv('VSMSI_RAW_DIR');
if isempty(raw), raw = fullfile(root,'data'); end
old = path;
restore = onCleanup(@() path(old));
addpath(fullfile(root,'third_party','mapVBVD'));
p = binshift_params(fullfile(root,'sequence'));
freq_hz = p.freq_hz;
% Same pairs and legacy slots as reconstruct_all, part A.
num = 9;
mids = (570:6:618)' + [0 2];
names = arrayfun(@(mid) sprintf('meas_MID%05d_FID%05d_pulseq.dat',mid,mid+2258), ...
    mids,'UniformOutput',false);
files_pfa = names(:,1)';
files_full = names(:,2)';
pff = [0.6 1];
T2MAP = zeros(100,100,num,3);
T2MAPsos = T2MAP;
img4i = T2MAP;
img4isos = T2MAP;
fit_seconds = zeros(num,2,2);
bins = zeros(100,100,12,num,2,'single');
hashes = cell(num,2);
for t = 1:num
    for a = 1:2
        file = fullfile(raw,names{t,a});
        assert(isfile(file),'Missing %s. Put the 18 .dat files in data/ or set VSMSI_RAW_DIR.',file);
        hashes{t,a} = binshift_sha256(file);
        r = binshift_reconstruct(file,pff(a),s);
        j = 2*a-1;
        T2MAP(:,:,t,j) = r.T2MAP;
        T2MAPsos(:,:,t,j) = r.T2MAPsos;
        img4i(:,:,t,j) = r.img4i;
        img4isos(:,:,t,j) = r.img4isos;
        fit_seconds(t,a,:) = r.fit_seconds;
        bins(:,:,:,t,a) = r.bins(:,:,:,1);
        fprintf('%s s=%+d TP%d %s done\n',datestr(now,31),s,t,names{t,a});
    end
end
reconstruction_frame = 'centered-fft-v1';
fields = {'reconstruction_frame','T2MAP','T2MAPsos','img4i','img4isos','num','fit_seconds','files_pfa','files_full'};
if s ~= 0
    binshift_s = s;
    binshift_method = 'kspace';
    binshift_freq_hz = freq_hz;
    fields = [fields {'binshift_s','binshift_method','binshift_freq_hz'}];
end
save(fullfile(work,'map.mat'),fields{:},'-v7.3');
save(fullfile(work,'bins.mat'),'bins','freq_hz','hashes','-v7');
g = binshift_sign_test(bins,freq_hz);
fprintf('C3 s=%+d: %d/18 slopes, mean %+.9f px/kHz\n',s,g.n,g.mean);
assert(g.n == 18 && (s == 0 || (s == 1 && abs(g.mean)<=0.10) || ...
    (s == -1 && g.mean>=-1.02 && g.mean<=-0.82)), ...
    'C3: stop and report the observed slopes. Do not change the windows or thresholds.');
binshift_opposite_stats(work);
end
