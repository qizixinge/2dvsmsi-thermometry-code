function imageset = rev_recon_channels(rawdatahd,necho,nsa,bins,pff,s)
% Use the same complex coil reconstruction before either combination.
if nargin<6, v=analysis_variant(); s=v.s; end
[~,~,~,imageset] = binshift_dataSOS(rawdatahd,necho,nsa,bins,pff,s,'kspace');
end
