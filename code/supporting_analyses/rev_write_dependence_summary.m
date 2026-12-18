% Publish a versioned noise summary. Only the final statistics run writes macros.
project=project_paths(); v=project.variant;
assert(v.s==1,'The historical summary is frozen. Run statistics_analysis_final to export its macros.');
A=load(fullfile(v.cache,'pseudoreplica_summary.mat'));
assert(isfield(A,'variant') && strcmp(A.variant,v.variant) && strcmp(A.map_sha256,v.map_sha256), ...
    'Rerun rev_pseudoreplica_analysis with the matching variant.');
OUT = A.OUT;
snr_replica = [OUT(1).snr(1) OUT(2).snr(1) OUT(1).snr(2) OUT(2).snr(2)];   % PFA-SOS Full-SOS PFA-MIP Full-MIP
n_replicas = [OUT(1).NR OUT(2).NR];
tp = OUT(1).tp;  assert(OUT(2).tp == tp,'rev:Tp','PFA and Full replicas are from different time points. Fix: rerun rev_pseudoreplica_analysis.m.');
source = sprintf('snr_replica: pseudo-replica simulation at time point %d (code/supporting_analyses/rev_pseudoreplica*.m)', tp);
A=rmfield(A,'OUT');
A.snr_replica=snr_replica; A.n_replicas=n_replicas; A.source=source; A.tp=tp;
assert(tp==3 && isequal(n_replicas,[200 200]) && all(isfinite(snr_replica)),'Rebuild the four TP3 chunks.');
save(v.noise,'-struct','A');
disp(snr_replica);
