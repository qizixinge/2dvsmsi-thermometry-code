function [img4i, img4mip, imagemag, imageset] = binshift_dataSOS(rawdatahd,necho,nsa,bins,pff,s,where,P)
%BINSHIFT_DATASOS  code/dataSOS.m with one added step: the per-bin readout shift.
% Same as code/dataSOS.m except that, before the bins are combined, the complex
% coil data of bin bi are shifted along the readout (dimension 2 of imageset,
% the image rows) by s*f(bi)/BWpx pixels (binshift_params). s = 0 skips the
% shift, so the s = 0 output is the unmodified dataSOS result (checked against
% the tracked maps by binshift_sensitivity.m).
%   where = 'kspace' (default): multiply the readout k-space of temp2 by the
%                     equivalent linear phase before the inverse FFT / POCS,
%                     i.e. demodulate each bin at its centre frequency.
%           'image' : shift the reconstructed complex coil image (linear phase
%                     after the inverse FFT / POCS). Identical for Full (linear
%                     reconstruction); differs slightly for PFA because POCS is
%                     non-linear (2026-12-13: largest ROI-mean T2 difference
%                     0.023 ms at time point 3).
% Extra outputs (computed from the same imageset):
%   img4mip  = maximum-intensity combination over bins, as code/dataprocessing.m
%   imagemag = coil-combined magnitude of every bin, Nx x Ny x bins x 4 centre
%              echoes, as code/datasosset.m (after the shift when s ~= 0).
% Positive shift = towards larger row index.
% Created 2026-12-13 (bin-shift comparison, as dataSOS_binshift.m); moved into the repository 2026-12-17.
if nargin < 7 || isempty(where), where = 'kspace'; end
assert(any(strcmp(where,{'kspace','image'})),'binshift:Where','where must be ''kspace'' or ''image''.');
if nargin<8, P = binshift_params(); end
shift_px = s * P.freq_hz / P.bw_px_hz;     % 1 x 12, pixels, per reconstruction bin index

Nxy=size(rawdatahd,1);
Nx=Nxy;iter=30;ave=4;
channel=size(rawdatahd,2);
if pff==1
    Ny=Nxy;
    Nyo=Nxy;
else
    Nyo=Nxy;
    Ny=round(Nyo*pff);
end
rawdatahd=permute(rawdatahd,[2 1 3]);%channel, Nx, Ny
nex=floor(Ny/necho);
rawdatahd=reshape(rawdatahd,[channel,Nx,necho+3,bins,nex,nsa]);
assert(bins==numel(P.freq_hz),'binshift:Bins','Expected %d bins. Fix: check binshift_params.',numel(P.freq_hz));
assert(Nx==P.nsamp,'binshift:Nx','Readout has %d samples, expected %d. Fix: check binshift_params.',Nx,P.nsamp);

if pff==1%without pocs, no problem
    pe_steps=(1:(necho*nex))-0.5*necho*nex-1;
    PEorder = zeros(necho, nex);
    for k = 1:necho
        negStart = Ny/2+1 - nex/2*k;
        negEnd = negStart + nex/2-1;
        posStart = Ny/2+1 + nex/2*(k-1);%0 position
        posEnd = posStart + nex/2-1;
        PEorder(k, 1:floor(nex/2)) = pe_steps(negStart:negEnd);
        PEorder(k, (floor(nex/2)+1):nex) = pe_steps(posStart:posEnd);
    end
else% with pocs
    btm=-floor(Ny-Nyo/2);%
    pe_steps=btm:(Nyo/2-1);
    pe_steps=circshift(pe_steps,[0,-1]);
    [~,iPEmin1]=min(abs(pe_steps));
    k0curr1=floor((iPEmin1-1)/nex)+1;
    k0prescr1=1;
    PEorder=circshift(reshape(pe_steps,[nex,necho])',k0prescr1-k0curr1);
    neworder=[necho,2:(necho-1)];
    PEorder(2:end,:)=PEorder(neworder,:);
    PEorder(3:end,end)=PEorder([necho,3:(necho-1)],end);
end

PEordernatr=PEorder+Nyo/2+1;% id of Ny
ctrech=[1 2 3 4];
imageset=zeros(channel,Nx,Nyo,bins,ave);
q = (1:Nx) - (Nx/2+1);                     % centred readout k index, -50..49
for id=1:ave
    for bi=1:bins
            k5d=squeeze(rawdatahd(:,:,:,bi,:,:));
            temp0=k5d;
            temp0(:,:,ctrech,:, :) = [];
            ceh=ctrech(id);
            temp0=cat(3,k5d(:,:,ceh,:, :), temp0);
            temp1=zeros(channel,Nx,Nyo,nsa);
            for ne=1:necho
                for nx=1:nex
                    temp1(:,:,PEordernatr(ne,nx),:)=reshape(temp0(:,:,ne,nx,:),[channel,Nx,nsa]);
                end
            end
            temp2=sum(temp1,4)/nsa;
            if strcmp(where,'kspace') && shift_px(bi) ~= 0
                % image(r) = 1/N sum_q K(q) exp(+i 2 pi q r/N) in the centred FFT used below,
                % so K(q) exp(-i 2 pi q a/N) moves the image content by +a rows.
                temp2 = temp2 .* reshape(exp(-1i*2*pi*q*shift_px(bi)/Nx),[1 Nx 1]);
            end
            if pff==1
                im1=reshape(ifftshift(ifftshift(ifft(ifft(ifftshift(ifftshift(temp2, 3),2), [],3),[],2), 3),2),channel,Nx,Nyo,1,1);
            else
                im1=reshape(pocsnew( temp2, iter, false ),channel,Nx,Nyo,1,1);
            end
            if strcmp(where,'image')
                im1 = binshift_apply(im1, shift_px(bi), 2);
            end
            imageset(:,:,:,bi,id)=im1;
    end
end
    imagemag=squeeze(sqrt(sum( abs(imageset).^2, 1)));
    img4=squeeze(sqrt(sum( abs(imagemag).^2, 3)));
img4i=img4;
img4mip=squeeze(max(imagemag,[],3));
end
