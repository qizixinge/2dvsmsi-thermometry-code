function s=analysis_stats(p,varargin)
% Reject stale statistics after a change to any input.
s=load(p.variant.stats,'inputs',varargin{:});
assert(isfield(s,'inputs') && isequal(s.inputs,analysis_inputs(p)), ...
    'Rerun statistics_analysis_final in this variant before the supporting analyses.');
end
