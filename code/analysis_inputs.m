function [stamp,noise,repeat] = analysis_inputs(p)
% Pin historical inputs by digest; new inputs must identify the same map.
v=p.variant;
stamp.variant=v.variant;
stamp.map_sha256=v.map_sha256;
files={v.map,v.noise,v.repeat,fullfile(p.data,'ROI_and_tempr_resolved.mat'), ...
    fullfile(p.data,'YX.mat'),fullfile(p.data,'phaseMAPr_and_magmap.mat')};
for i=1:numel(files)
    [~,name,ext]=fileparts(files{i});
    stamp.files{i}=[name ext];
    stamp.sha256{i}=binshift_sha256(files{i});
end
noise=load(v.noise);
repeat=load(v.repeat);
fixmsg='Rebuild the noise and repeat summaries with matching VSMSI_VARIANT, or restore the frozen historical inputs.';
if v.s
    for item={noise,repeat}
        x=item{1};
        assert(isfield(x,'variant') && strcmp(x.variant,v.variant) && isfield(x,'map_sha256') && strcmp(x.map_sha256,v.map_sha256),fixmsg);
    end
else
    assert(strcmp(stamp.sha256{2},'b001d5a071bdd6cb5a9292ae9b9b99574727f0406b9377ce7b9a1e16e24eb460') && ...
           strcmp(stamp.sha256{3},'f07a127a0afbd11d3c9cc4a169b868f899e4df4fbff35a51a801c33a33401b3f'),fixmsg);
end
assert(noise.tp==3 && isequal(noise.n_replicas,[200 200]) && numel(noise.snr_replica)==4 && ...
    all(isfinite(noise.snr_replica) & noise.snr_replica>0),fixmsg);
assert(isequal(repeat.mids(:)',571:6:619) && all(repeat.nadc==1872),fixmsg);
for field={'A1','A2','T1','T2'}
    x=repeat.(field{1});
    assert(isequal(size(x),[9 4]) && all(isfinite(x),'all'),fixmsg);
end
end
