function verify_binshift_opposite(s, work, replay)
% Check fresh raw reconstructions. For C5, work is the original -1 run and
% replay is a separate -1 run from a clean copy. Run C4 separately (see docs).
root = fileparts(fileparts(mfilename('fullpath')));
results = fullfile(root,'results');
base = 'T2MAP_and_img4i_native100';
tex = 'numbers_binshift_opposite.tex';
if nargin == 3
    assert(s == -1 && ~strcmp(work,replay),'Use two distinct opposite-sign runs.');
    verify_binshift_opposite(-1,replay);
    assert(isequal(bytes(fullfile(replay,tex)),bytes(fullfile(work,tex)), ...
        bytes(fullfile(results,tex))),'C5: compare the macro files and check clean replay inputs.');
    compare_maps(fullfile(replay,'map.mat'),fullfile(root,'data',[base '_binshift_opposite.mat']));
    fprintf('PASS C5: replay, first run and repository macros byte-identical, SHA-256 %s\n', ...
        binshift_sha256(fullfile(results,tex)));
    return
end

B = load(fullfile(work,'bins.mat'));
p = binshift_params(fullfile(root,'sequence'));
assert(isequal(size(B.bins),[100 100 12 9 2]) && isequal(B.freq_hz,p.freq_hz) && ...
    all(isfinite(B.bins),'all'),'Check all 18 first echoes and the sequence order.');
g = binshift_sign_test(B.bins,B.freq_hz);
fprintf('C3 s=%+d: %d/18 slopes, mean %+.9f px/kHz\n',s,g.n,g.mean);
assert(g.n == 18 && all(isfinite(g.K),'all'),'C3: stop, missing slopes.');
switch s
    case 1
        assert(g.mean >= -0.10 && g.mean <= 0.10,'C3: stop, +1 outside fixed limits.');
        ref = [base '_binshift.mat'];
        prefix = 'n';
        tag = 'C1';
    case 0
        ref = [base '.mat'];
        prefix = 'nUnc';
        tag = 'C2';
    case -1
        assert(g.mean >= -1.02 && g.mean <= -0.82,'C3: stop, -1 outside fixed limits.');
        tag = 'opposite';
    otherwise
        error('Use -1, 0 or +1.');
end
map = fullfile(work,'map.mat');
x = load(map);
assert(x.num == 9 && all(isfinite(x.fit_seconds),'all') && all(x.fit_seconds>0,'all'), ...
    'Check all 18 pairs of fit times.');
for key = {'T2MAP','T2MAPsos','img4i','img4isos'}
    a = x.(key{1});
    assert(isequal(size(a),[100 100 9 3]) && all(isfinite(a),'all') && ...
        all(any(a(:,:,:,[1 3])>0,[1 2]),'all'),'Check all PFA and Full maps for %s.',key{1});
end
if s ~= 0
    assert(x.binshift_s == s && strcmp(x.binshift_method,'kspace') && ...
        isequal(x.binshift_freq_hz,p.freq_hz),'Check sign, method and bin order.');
end
if s ~= -1
    compare_maps(map,fullfile(root,'data',ref));
    if s == 0
        expected = binshift_read_macros(fullfile(results,'numbers_uncorrected.tex'));
    else
        expected = read_pair(results);
    end
end
for f = {'statistics_analysis_final.m',fullfile('supporting_analyses','paired_bootstrap_tests.m')}
    assert(isequal(bytes(fullfile(root,'code',f{1})),bytes(fullfile(work,'code',f{1}))), ...
        'Restore the unmodified analysis script %s.',f{1});
end
out = fullfile(work,'results');
st = load(fullfile(out,'statistics_results_final.mat'),'SEED','NB','BA_TPS','n_tp','loocv_cfg','inputs','bootstrap_indices');
assert(st.SEED == 20260830 && st.NB == 20000 && st.n_tp == 9 && isequal(st.BA_TPS,3:9) && ...
    isequal(size(st.bootstrap_indices),[9 20000]) && strcmp(st.inputs.map_sha256,binshift_sha256(map)), ...
    'Check seed, draws, acquisition selection and input hash.');
for k = 1:numel(st.loocv_cfg)
    assert(isequal(size(st.loocv_cfg{k}{1}),[9 4]),'Check all nine time points and four ROIs.');
end
actual = read_pair(out);
got = binshift_read_macros(fullfile(work,tex));
names = strsplit([ ...
    'BaLoaFull BaLoaPfa CvFullMip CvFullSos CvPfaMip CvPfaSos ' ...
    'DemFull DemHiFull DemHiPfa DemLoFull DemLoPfa DemPfa ' ...
    'FarRmseFullFwdII FarRmseFullFwdIII FarRmsePfaFwdII FarRmsePfaFwdIII ' ...
    'NbrCvMedFullMip NbrCvMedFullSos NbrCvMedPfaMip NbrCvMedPfaSos ' ...
    'NbrRmsMedFullSos NbrRmsMedPfaSos NbrSosLtMipFull NbrSosLtMipPfa ' ...
    'PairDiff PairDiffHi PairDiffLo PoolFullSos PoolHiFullSos PoolHiPfaSos ' ...
    'PoolLoFullSos PoolLoPfaSos PoolPfaSos RmsNearFullSos RmsNearPfaSos ' ...
    'RmsOverallCommonFullMip RmsOverallCommonFullSos RmsOverallCommonPfaMip RmsOverallCommonPfaSos ' ...
    'RmsOverallFullMip RmsOverallFullSos RmsOverallPfaMip RmsOverallPfaSos ' ...
    'RmsRemoteFullSos RmsRemotePfaSos RmseMaxMip RmseMaxSos RmseMinMip RmseMinSos ' ...
    'SdFitSosMax SdFitSosMin TestCvDiffFull TestCvDiffHiFull TestCvDiffHiPFA ' ...
    'TestCvDiffLoFull TestCvDiffLoPFA TestCvDiffPFA TestCvPrelFull TestCvPrelPFA TestPairPrel ' ...
    ]);
names = names(~cellfun('isempty',names));
assert(numel(unique(names)) == 60 && got.Count == 60,'Check the exact 60-name allowlist.');
for i = 1:numel(names)
    name = names{i};
    value = got(['nOpp' name]);
    assert(strcmp(value,actual(['n' name])) && isfinite(str2double(regexprep(value,'^[=<]',''))), ...
        'Check the original unrounded string and finiteness for %s.',name);
    if s ~= -1
        assert(strcmp(value,expected([prefix name])),'Check archived string for %s.',name);
    end
end
fprintf('PASS %s s=%+d: 60/60 exact strings, 9 x 4 observations, 20000 draws\n',tag,s);
end

function compare_maps(file,ref)
x = load(file);
y = load(ref);
assert(isequal(sort(fieldnames(x)),sort(fieldnames(y))),'Check map fields against the reference.');
for key = setdiff(fieldnames(y),{'fit_seconds'})'
    assert(isequal(x.(key{1}),y.(key{1})),'Check %s against %s.',key{1},ref);
end
fprintf('All fields except fit_seconds equal, max absolute numeric difference = 0 (%s)\n',ref);
end

function m = read_pair(folder)
m = binshift_read_macros(fullfile(folder,'numbers.tex'));
b = binshift_read_macros(fullfile(folder,'numbers_paired_tests.tex'));
for key = keys(b)
    assert(~isKey(m,key{1}),'Check duplicate macro %s.',key{1});
    m(key{1}) = b(key{1});
end
end

function data = bytes(file)
fid = fopen(file,'rb');
assert(fid>=0,'Restore missing file %s.',file);
data = fread(fid,Inf,'*uint8');
fclose(fid);
end
