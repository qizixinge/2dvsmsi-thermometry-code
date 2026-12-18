function calibration_figures()
% Redraw the two calibration panels without slope and R^2 annotations using
% code/statistics_analysis_final.m, which it does not change: it runs a temporary copy of that script in which
% the three text() calls of calib_figure() do nothing, with all outputs redirected to a temporary folder
% (under the variant cache). Only the two calibration panels are replaced.
% Run with paper_results after the annotated figures have been generated.

tools = fileparts(mfilename('fullpath'));
root  = fileparts(fileparts(tools));
src   = fullfile(root,'code','statistics_analysis_final.m');
if ~isfile(src), error('calibration:src','Analysis script not found: %s. Fix: run this tool from a complete checkout.',src); end
txt = fileread(src,'Encoding','UTF-8');
key = 'text(36.3,';
n = numel(strfind(txt,key));
if n ~= 3
    error('calibration:patch',['Expected 3 annotation calls "%s" in %s, found %d. Fix: calib_figure() has changed; ' ...
        'update the patch in code/supporting_analyses/calibration_figures.m.'],key,src,n);
end
txt = strrep(txt,key,'panel_no_text(36.3,');
txt = [txt newline 'function panel_no_text(varargin), end' newline];

addpath(fullfile(root,'code'));
v=analysis_variant();
if ~isfolder(v.cache), mkdir(v.cache); end
work = tempname(v.cache);                       % left in place after the run (a few MB in the temp folder)
paper = fullfile(work,'paper');
mkdir(paper);
mkdir(fullfile(paper,'results')); mkdir(fullfile(paper,'figures'));
txt=strrep(txt,'project = project_paths();', ...
    ['project = project_paths(); project.results=fullfile(fileparts(mfilename(''fullpath'')),''paper'',''results''); ' ...
    'project.figures=fullfile(fileparts(mfilename(''fullpath'')),''paper'',''figures'');']);
assert(contains(txt,'project.results=fullfile'),'Check statistics script path initialization.');
script = fullfile(work,'statistics_analysis_final_nostats.m');
fid = fopen(script,'w','n','UTF-8');  fwrite(fid,txt,'char');  fclose(fid);

here = pwd;
evalin('base',sprintf('run(''%s'');',strrep(script,'''','''''')));   % the script starts with "clear": run it in the base workspace
cd(here);
close all;

new_fig = fullfile(paper,'figures');  new_res = fullfile(paper,'results');
ref_fig=v.figures; ref_res=v.results;
out_fig=v.mpfigures;
if ~isfolder(out_fig), mkdir(out_fig); end
lines = {sprintf('calibration_figures.m, %s, MATLAB %s', datestr(now,'yyyy-mm-dd HH:MM'), version)};
same_numbers = strcmp(strrep(fileread(fullfile(new_res,'numbers.tex'),'Encoding','UTF-8'),char(13),''), ...
                      strrep(fileread(fullfile(ref_res,'numbers.tex'),'Encoding','UTF-8'),char(13),''));
lines{end+1} = sprintf('numbers.tex of the temporary run equals the selected numbers.tex: %s', yesno(same_numbers));
d = dir(fullfile(new_fig,'*.png'));
patched = {'Fig4_calibration_SOS.png','FigS1_calibration_MIP.png'};
for i = 1:numel(d)
    nm = d(i).name;  A = imread(fullfile(new_fig,nm));
    if ~isfile(fullfile(ref_fig,nm)), lines{end+1} = sprintf('%-28s %dx%d  no tracked file to compare with', nm, size(A,2), size(A,1)); continue; end %#ok<AGROW>
    B = imread(fullfile(ref_fig,nm));
    if isequal(size(A),size(B))
        df = any(A ~= B, 3);
        note = sprintf('same size as tracked file, %d of %d pixels differ (%.3f%%), largest difference %d grey levels', ...
            nnz(df), numel(df), 100*nnz(df)/numel(df), max(abs(double(A(:))-double(B(:)))));
    else
        note = sprintf('SIZE DIFFERS from tracked file (%dx%d)', size(B,2), size(B,1));
    end
    if any(strcmp(nm,patched)), tag = 'patched  '; else, tag = 'unpatched'; end
    lines{end+1} = sprintf('%-28s %s %dx%d  %s', nm, tag, size(A,2), size(A,1), note); %#ok<AGROW>
end
for i = 1:numel(patched)
    copyfile(fullfile(new_fig,patched{i}), fullfile(out_fig,patched{i}));
end
if ~isfolder(v.mpresults), mkdir(v.mpresults); end
rep=fullfile(v.mpresults,'calibration_figures_report.txt');
fid = fopen(rep,'w');  fprintf(fid,'%s\n',lines{:});  fclose(fid);
fprintf('%s\n',lines{:});
if ~same_numbers
    error('calibration:regression',['numbers.tex of the temporary run differs from the selected numbers.tex, so the redrawn figures may not ' ...
        'show the archived analysis. Fix: compare %s with the tracked file before using the figures.'],fullfile(new_res,'numbers.tex'));
end
end

function s = yesno(c), if c, s = 'yes'; else, s = 'NO'; end, end
