function M = binshift_read_macros(file)
%BINSHIFT_READ_MACROS  \newcommand{\nName}{value} lines of a numbers*.tex file as a containers.Map name -> value string.
% Names are stored without the backslash (e.g. 'nRmsOverallPfaSos').  Part of binshift_sensitivity.m.
if ~isfile(file), error('binshift:Macros','Macro file not found: %s. Fix: check the path or rerun the script that writes it.',file); end
txt = fileread(file);
tok = regexp(txt,'\\newcommand\{\\(n[A-Za-z]+)\}\{([^}\r\n]*)\}','tokens');
M = containers.Map('KeyType','char','ValueType','char');
for i = 1:numel(tok)
    if isKey(M,tok{i}{1}), error('binshift:MacroDup','Macro %s defined twice in %s.',tok{i}{1},file); end
    M(tok{i}{1}) = tok{i}{2};
end
end
