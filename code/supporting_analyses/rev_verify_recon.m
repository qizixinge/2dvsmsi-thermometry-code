% Check that rev_recon_channels + rev_t2fit reproduce the saved native-grid maps.
here = fileparts(mfilename('fullpath')); root = fileparts(here);
addpath(root); addpath(here);
project = project_paths(); addpath(project.mapvbvd);
S1f = load(project.variant.map,'T2MAP','T2MAPsos','img4i','img4isos');
% time points 1 (acquisition 1, newly added) and 3 (illustrated time point)
files = {'meas_MID00570_FID02828_pulseq.dat', 0.6, 1, 1; 'meas_MID00572_FID02830_pulseq.dat', 1, 3, 1; ...
         'meas_MID00582_FID02840_pulseq.dat', 0.6, 1, 3; 'meas_MID00584_FID02842_pulseq.dat', 1, 3, 3};
for f = 1:size(files,1)
    tw = mapVBVD(fullfile(project.raw,files{f,1})); raw = tw{end}.image(); clear tw
    tic; ims = rev_recon_channels(raw,10,1,12,files{f,2}); trec = toc;
    mag = squeeze(sqrt(sum(abs(ims).^2,1)));          % Nx Nyo bins 4
    sos = squeeze(sqrt(sum(mag.^2,3)));               % Nx Nyo 4
    mip = squeeze(max(mag,[],3));
    v = files{f,3};  tpi = files{f,4};
    d_sos = max(abs(sos(:,:,2) - S1f.img4isos(:,:,tpi,v)),[],'all')/max(sos(:,:,2),[],'all');
    d_mip = max(abs(mip(:,:,2) - S1f.img4i(:,:,tpi,v)),[],'all')/max(mip(:,:,2),[],'all');
    tic; t2s = reshape(rev_t2fit(reshape(sos(:,:,2:4),[],3)),100,100); tfit = toc;
    t2m = reshape(rev_t2fit(reshape(mip(:,:,2:4),[],3)),100,100);
    ref_s = S1f.T2MAPsos(:,:,tpi,v); ref_m = S1f.T2MAP(:,:,tpi,v);
    % The unmasked voxel-list fit is retained for noise propagation.
    % Apply the main edge mask independently to obtain comparable maps.
    edge = true(100); edge(11:90,11:90)=false;
    im=sos(:,:,2); t2s(im<3*max(im(edge)))=0;
    im=mip(:,:,2); t2m(im<3*max(im(edge)))=0;
    d=[max(abs(sos(:,:,2)-S1f.img4isos(:,:,tpi,v)),[],'all'), ...
       max(abs(mip(:,:,2)-S1f.img4i(:,:,tpi,v)),[],'all'), ...
       max(abs(t2s-ref_s),[],'all'), max(abs(t2m-ref_m),[],'all')];
    fprintf('TP%d pff %.1f: max differences %s\n',tpi,files{f,2},mat2str(d));
    assert(all(d==0),'Check the channel reconstruction, fit grid and edge mask before running replicas.');
    if tpi==3
        j=(v+1)/2;
        img4isos(:,:,j)=sos(:,:,2); img4i(:,:,j)=mip(:,:,2);
        T2MAPsos(:,:,j)=t2s; T2MAP(:,:,j)=t2m;
    end
end
if ~isfolder(project.variant.cache), mkdir(project.variant.cache); end
save(fullfile(project.variant.cache,'zero.mat'),'img4isos','img4i','T2MAPsos','T2MAP');
