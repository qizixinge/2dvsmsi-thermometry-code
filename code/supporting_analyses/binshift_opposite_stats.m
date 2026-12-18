function binshift_opposite_stats(work)
%BINSHIFT_OPPOSITE_STATS Run the two release scripts on a fresh raw reconstruction.
% Only called with an absolute scratch path by binshift_opposite.
src = fileparts(fileparts(mfilename('fullpath')));
data = fullfile(fileparts(src),'data');
map = fullfile(work,'map.mat');
z = load(map,'files_pfa','files_full');
s = 0;
if ismember('binshift_s',who('-file',map))
    h = load(map,'binshift_s');
    s = h.binshift_s;
end
B = load(fullfile(work,'bins.mat'));
g = binshift_sign_test(B.bins,B.freq_hz);
code = fullfile(work,'code');
support = fullfile(code,'supporting_analyses');
inputs = fullfile(work,'data');
out = fullfile(work,'results');
assert(~isfolder(code) && ~isfolder(inputs) && ~isfolder(out),'Use a fresh run directory.');
mkdir(support);
mkdir(inputs);
mkdir(out);
% No archived maps or macro files enter this tree. The historical auxiliary
% files retain their original hashes and are checked by analysis_inputs.
for f = {'ROI_and_tempr_resolved.mat','YX.mat','phaseMAPr_and_magmap.mat', ...
        'noise_dependence_summary.mat','rev_2b_blocks.mat'}
    copyfile(fullfile(data,f{1}),inputs);
end
files = dir(fullfile(src,'*.m'));
for k = 1:numel(files)
    if ~strcmp(files(k).name,'analysis_variant.m')
        copyfile(fullfile(src,files(k).name),code);
    end
end
for f = {'paired_bootstrap_tests.m','binshift_sha256.m'}
    copyfile(fullfile(src,'supporting_analyses',f{1}),support);
end
% The archive resolver pins a specific map digest. Use an isolated resolver
% with the actual map hash. Here v.s selects only the historical auxiliary
% checks and output layout. The reconstruction sign is recorded separately.
v.variant = sprintf('raw_s%+d_historical_aux',s);
v.s = 0;
v.paper = work;
v.figures = fullfile(work,'figures');
v.results = out;
v.mpresults = out;
v.stats = fullfile(out,'statistics_results_final.mat');
v.map = map;
v.map_sha256 = binshift_sha256(map);
v.noise = fullfile(inputs,'noise_dependence_summary.mat');
v.repeat = fullfile(inputs,'rev_2b_blocks.mat');
save(fullfile(code,'paths.mat'),'-struct','v');
write_lines(fullfile(code,'analysis_variant.m'),{ ...
    'function v = analysis_variant()', ...
    'v = load(fullfile(fileparts(mfilename(''fullpath'')),''paths.mat''));', ...
    'end'});
% The release script constructs graphics unconditionally. Keep handles
% invisible and suppress only its export calls in this private workspace.
mkdir(fullfile(code,'private'));
write_lines(fullfile(code,'private','exportgraphics.m'), ...
    {'function exportgraphics(varargin)','end'});

oldPath = path;
oldDir = pwd;
visible = get(groot,'DefaultFigureVisible');
restore = onCleanup(@() restore_session(oldDir,oldPath,visible));
set(groot,'DefaultFigureVisible','off');
cd(code);
addpath(code,support);
assert(strcmp(which('project_paths'),fullfile(code,'project_paths.m')) && ...
    strcmp(which('analysis_variant'),fullfile(code,'analysis_variant.m')), ...
    'Check MATLAB path precedence before running isolated statistics.');
isolated_run(fullfile(code,'statistics_analysis_final.m'));
close all;
isolated_run(fullfile(support,'paired_bootstrap_tests.m'));
assert(isempty(dir(fullfile(v.figures,'*.png'))),'Check the private export suppression.');
clear restore

main = binshift_read_macros(fullfile(out,'numbers.tex'));
paired = binshift_read_macros(fullfile(out,'numbers_paired_tests.tex'));
names = split([ ...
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
assert(numel(unique(names)) == 60,'Check the supplemental macro list.');
lines = cell(numel(names),1);
for i = 1:numel(names)
    key = ['n' names{i}];
    if startsWith(key,'nTest'), value = paired(key); else, value = main(key); end
    assert(isfinite(str2double(regexprep(value,'^[=<]',''))),'Check nonfinite %s in scratch results.',key);
    lines{i} = sprintf('\\newcommand{\\nOpp%s}{%s}',names{i},value);
end
write_lines(fullfile(work,'numbers_binshift_opposite.tex'),lines);
stats = load(v.stats,'inputs','SEED','NB','BA_TPS','C2D','C2D_full','CPRF');
assert(strcmp(stats.inputs.map_sha256,v.map_sha256),'Check the actual statistics input hash.');
summary = {sprintf('Sensitivity only: s=%+d, kspace before POCS, native 100 x 100, MATLAB %s',s,version)
    sprintf('Time points 1-9, BA/Deming %s, bootstrap seed %d, draws %d',mat2str(stats.BA_TPS),stats.SEED,stats.NB)
    sprintf('ROI centres (row,column): PFA %s Full %s GRE %s',mat2str(stats.C2D),mat2str(stats.C2D_full),mat2str(stats.CPRF))
    'Historical noise and repeat summaries only for isolated script compatibility. No SNR or repeat estimates exported.'
    sprintf('Echo 1 midpoint regression: n=%d mean k=%+.9f px/kHz',g.n,g.mean)
    'Time point, acquisition, raw SHA-256, slope (px/kHz), fitted bins'};
files = [z.files_pfa(:) z.files_full(:)];
for t = 1:9
    for a = 1:2
        summary{end+1,1} = sprintf('%d %s %s %+.9f %d',t,files{t,a},B.hashes{t,a},g.K(t,a),g.NB(t,a));
    end
end
for i = 1:numel(stats.inputs.files)
    summary{end+1,1} = sprintf('Input SHA-256 %s %s',stats.inputs.files{i},stats.inputs.sha256{i});
end
write_lines(fullfile(work,'binshift_opposite_results.txt'),[summary; lines]);
end

function isolated_run(file)
% The main script starts with clear.
run(file);
end

function restore_session(folder,oldPath,visible)
cd(folder);
path(oldPath);
set(groot,'DefaultFigureVisible',visible);
end

function write_lines(file,lines)
fid = fopen(file,'wb');
assert(fid>=0,'Check write permissions for %s.',file);
cleanup = onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',lines{:});
end
