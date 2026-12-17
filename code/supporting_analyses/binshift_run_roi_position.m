function out = binshift_run_roi_position(project, stats, mapsfile)
%BINSHIFT_RUN_ROI_POSITION Run the unchanged script in the matching statistics tree.
% Reuse the fresh code/data copies (no .dat) and paper/results from
% binshift_run_statistics. The ROI script writes its .mat via VSMSI_REV_DIR
% and its .tex via project_paths, which uses VSMSI_OUTPUT_DIR.
work = stats.work;
paper = fullfile(work,'paper');
results = fullfile(paper,'results');
code = fullfile(work,'code');
support = fullfile(code,'supporting_analyses');
script = 'rev_roi_position_sensitivity.m';
assert(startsWith(work,tempdir) && strcmp(stats.matfile,fullfile(results,'statistics_results_final.mat')) ...
    && isfile(stats.matfile) && isempty(dir(fullfile(work,'data','*.dat'))), ...
    'binshift:RoiTree','Invalid temporary statistics tree %s. Fix: rerun binshift_run_statistics first.',work);
assert(strcmp(binshift_sha256(fullfile(work,'data','T2MAP_and_img4i_native100.mat')),binshift_sha256(mapsfile)), ...
    'binshift:RoiMaps','Wrong maps under %s. Fix: pass the statistics run for %s.',work,mapsfile);
if ~isfolder(support), mkdir(support); end
copyfile(fullfile(project.code,'supporting_analyses',script),fullfile(support,script));

names = {'VSMSI_OUTPUT_DIR','VSMSI_RAW_DIR','VSMSI_REV_DIR'};
old = cellfun(@getenv,names,'UniformOutput',false);
old_path = path;  here = pwd;
restore = onCleanup(@() restore_env(names,old,old_path,here));
setenv('VSMSI_OUTPUT_DIR',paper);
setenv('VSMSI_RAW_DIR','');  setenv('VSMSI_REV_DIR',results);
cd(support);  addpath(code);
p = project_paths();
assert(strcmp(p.root,work) && strcmp(p.results,results),'binshift:RoiPaths', ...
    'ROI paths do not resolve inside %s. Fix: check which project_paths is on the MATLAB path.',work);
run_isolated(fullfile(support,script));

out.tex = fullfile(results,'numbers_roi_position.tex');
out.matfile = fullfile(results,'roi_position_sensitivity.mat');
assert(isfile(out.tex) && isfile(out.matfile),'binshift:RoiOutput', ...
    'Missing ROI output in %s. Fix: check both VSMSI_OUTPUT_DIR and VSMSI_REV_DIR.',results);
% Check the actual calibration used by the ROI script against this run's FAR.
S = load(stats.matfile,'FAR');
R = load(out.matfile,'mfwd');
variants = {'PFA-SOS','Full-SOS'};
for i = 1:numel(variants)
    hit = strcmp({S.FAR.variant},variants{i}) & strcmp({S.FAR.scheme},'fwd');
    assert(nnz(hit) == 1 && R.mfwd(i) == S.FAR(hit).slopes(1),'binshift:RoiFar', ...
        'ROI slope differs from %s FAR in %s. Fix: use the statistics from the same map run.',variants{i},stats.matfile);
end
out.mfwd = R.mfwd;
end

function run_isolated(script)
run(script);
end

function restore_env(names,old,old_path,here)
cd(here);  path(old_path);
for i = 1:numel(names), setenv(names{i},old{i}); end
end
