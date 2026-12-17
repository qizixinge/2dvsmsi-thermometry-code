function out = binshift_run_statistics(project, mapsfile, label, paired_script)
%BINSHIFT_RUN_STATISTICS  Run the unchanged code/statistics_analysis_final.m on another map file, in a temporary copy.
%   out = binshift_run_statistics(project, mapsfile, label)
%   out = binshift_run_statistics(project, mapsfile, label, paired_script)
% The analysis script reads data/T2MAP_and_img4i_native100.mat relative to its own copy of code/project_paths.m.
% This function therefore builds a temporary tree <tempdir>/code (all top-level .m files of code/, unchanged),
% <tempdir>/data (every file of data/ except raw *.dat, then mapsfile copied over T2MAP_and_img4i_native100.mat)
% and redirects all outputs to <tempdir>/paper with VSMSI_PAPER_DIR and VSMSI_OUTPUT_DIR (VSMSI_RAW_DIR is
% cleared during the run).  Nothing in the repository is written.  The temporary tree is left in place (about
% 40 MB) so that its outputs can be inspected; out.work is its path.
%   out.numbers  path of the numbers.tex written by the run;  out.matfile  its statistics_results_final.mat
%   out.seconds  run time.
% With paired_script (file name in code/supporting_analyses/, e.g. the paired cluster-bootstrap tests), that unchanged
% script is copied to <tempdir>/code/supporting_analyses and run after the statistics, in the same temporary tree; it
% reads the temporary statistics_results_final.mat.  out.paired_tex / out.paired_txt are its two output files.
% The MATLAB path is restored afterwards (the analysis scripts add their own folders to it).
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
old_path = path;
on_path = contains([pathsep path pathsep], [pathsep project.code pathsep]);
if on_path, rmpath(project.code); end             % the copy's functions must win (run() also cds into the copy)
here = pwd;
t0 = tic;
try
    run_isolated(fullfile(work,'code','statistics_analysis_final.m'));
    cd(here);  close all;
    out.seconds = toc(t0);
    out.paired_seconds = NaN;  out.paired_tex = '';  out.paired_txt = '';
    if nargin >= 4 && ~isempty(paired_script)
        mkdir(fullfile(work,'code','supporting_analyses'));
        copyfile(fullfile(project.code,'supporting_analyses',paired_script), fullfile(work,'code','supporting_analyses',paired_script));
        t1 = tic;
        run_isolated(fullfile(work,'code','supporting_analyses',paired_script));
        cd(here);  close all;
        out.paired_seconds = toc(t1);
        hit = dir(fullfile(work,'**','numbers_paired_tests.tex'));     % the output folder of the paired script differs between repositories
        if numel(hit) == 1
            out.paired_tex = fullfile(hit.folder,hit.name);  out.paired_txt = fullfile(hit.folder,'paired_tests_results.txt');
        else
            error('binshift:PairedOut','The temporary run of %s wrote no numbers_paired_tests.tex under %s. Fix: read the MATLAB output above.',paired_script,work);
        end
    end
catch err
    cd(here);  path(old_path);
    rethrow(err);
end
path(old_path);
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
