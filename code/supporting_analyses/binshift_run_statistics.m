function out = binshift_run_statistics(project, mapsfile, label)
%BINSHIFT_RUN_STATISTICS  Run the unchanged code/statistics_analysis_final.m on another map file, in a temporary copy.
%   out = binshift_run_statistics(project, mapsfile, label)
% The analysis script reads data/T2MAP_and_img4i_native100.mat relative to its own copy of code/project_paths.m.
% This function therefore builds a temporary tree <tempdir>/code (all top-level .m files of code/, unchanged),
% <tempdir>/data (every file of data/ except raw *.dat, then mapsfile copied over T2MAP_and_img4i_native100.mat)
% and redirects all outputs to <tempdir>/paper with VSMSI_PAPER_DIR and VSMSI_OUTPUT_DIR (VSMSI_RAW_DIR is
% cleared during the run).  Nothing in the repository is written.  The temporary tree is left in place (about
% 40 MB) so that its outputs can be inspected; out.work is its path.
%   out.numbers  path of the numbers.tex written by the run;  out.matfile  its statistics_results_final.mat
%   out.seconds  run time.
% The analysis script itself is not changed; only its input map file and its output folder differ.
% Part of binshift_sensitivity.m (2026-12-17).
src = fullfile(project.code,'statistics_analysis_final.m');
if ~isfile(src), error('binshift:StatsSrc','Analysis script not found: %s. Fix: run from a complete checkout.',src); end
work = [tempname '_binshift_' label];
mkdir(fullfile(work,'code'));  mkdir(fullfile(work,'data'));  mkdir(fullfile(work,'paper'));
d = dir(fullfile(project.code,'*.m'));
for i = 1:numel(d), copyfile(fullfile(d(i).folder,d(i).name), fullfile(work,'code',d(i).name)); end
d = dir(project.data);
for i = 1:numel(d)
    if d(i).isdir || endsWith(lower(d(i).name),'.dat'), continue; end
    copyfile(fullfile(d(i).folder,d(i).name), fullfile(work,'data',d(i).name));
end
copyfile(mapsfile, fullfile(work,'data','T2MAP_and_img4i_native100.mat'), 'f');
names = {'VSMSI_PAPER_DIR','VSMSI_OUTPUT_DIR','VSMSI_RAW_DIR'};
old = cellfun(@getenv, names, 'UniformOutput', false);
restore = onCleanup(@() restore_env(names, old));
setenv('VSMSI_PAPER_DIR', fullfile(work,'paper'));  setenv('VSMSI_OUTPUT_DIR', fullfile(work,'paper'));  setenv('VSMSI_RAW_DIR','');
on_path = contains([pathsep path pathsep], [pathsep project.code pathsep]);
if on_path, rmpath(project.code); end             % the copy's functions must win (run() also cds into the copy)
here = pwd;
t0 = tic;
try
    run_isolated(fullfile(work,'code','statistics_analysis_final.m'));
catch err
    cd(here);  if on_path, addpath(project.code); end
    rethrow(err);
end
out.seconds = toc(t0);
cd(here);  close all;
if on_path, addpath(project.code); end
out.work = work;
out.numbers = fullfile(work,'paper','results','numbers.tex');
out.matfile = fullfile(work,'paper','results','statistics_results_final.mat');
if ~isfile(out.numbers) || ~isfile(out.matfile)
    error('binshift:StatsOut','The temporary statistics run (%s) wrote no numbers.tex/statistics_results_final.mat under %s. Fix: read the MATLAB output above.',label,fullfile(work,'paper'));
end
end

function restore_env(names, old)
for i = 1:numel(names), setenv(names{i}, old{i}); end
end

function run_isolated(script)
% statistics_analysis_final.m starts with "clear": run it in this otherwise empty workspace.
run(script);
end
