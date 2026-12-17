function G = binshift_sign_test(B, freq_hz, opt)
%BINSHIFT_SIGN_TEST  Sign of the per-bin readout shift from the rod-end centroid midpoints (specification: see binshift_sensitivity.m).
%   G = binshift_sign_test(B, freq_hz)        settings of the specification (sections 3-4)
%   G = binshift_sign_test(B, freq_hz, opt)   sensitivity variants: opt.fmin_khz, opt.mult (fields not given keep
%                                             the specified values); the decision is then only descriptive.
%   B        uncorrected per-bin magnitude images (coil sum of squares), rows x cols x 12 bins x 9 time points x
%            2 variants [PFA Full], one centre echo.
%   freq_hz  1 x 12 centre frequency of each bin (binshift_params).
% Fixed settings (spec section 3): columns 37-64; upper half-window rows 25-54, lower half-window rows 56-85 (row 55,
% the middle of the rod, unused); a pixel counts if its magnitude exceeds 3 x the maximum of the 10-pixel image border
% of the same bin image; weight = magnitude^2; a half-window has signal if at least 5 pixels count; only bins with
% |f| >= 1.8 kHz; a file is fitted if at least 3 such bins have signal in both half-windows.  Midpoint
% m = (row centroid upper + row centroid lower)/2, least-squares line m = m0 + k f (f in kHz); control slope kp
% from the column centroids in the same way.
% Decision (spec section 4), all three needed for "determined":
%   1  at least 8 of 9 PFA files and 8 of 9 Full files have k of the common sign (sign of the mean k);
%   2  0.26 <= |mean k| <= 0.78 px/kHz and the 95% t interval of the k values excludes 0;
%   3  mean |kp| < 0.13 px/kHz.
%   k < 0: +f content is displaced toward smaller rows, correction s = +1;  k > 0: s = -1.
% Part of code/supporting_analyses/binshift_sensitivity.m (2026-12-17); the logic is that of the 2026-12-17 script
% binshift_sign_midpoint.m written to the specification.
if nargin < 3, opt = struct(); end
cfg = struct('cols',37:64,'top',25:54,'bot',56:85,'edge',10,'mult',3,'minpix',5,'fmin_khz',1.8,'minbins',3, ...
             'nsame',8,'kmin',0.26,'kmax',0.78,'kpmax',0.13);
fn = fieldnames(opt);
for i = 1:numel(fn), cfg.(fn{i}) = opt.(fn{i}); end
f = freq_hz(:)'/1000;
[~,~,nb,nt,nv] = size(B);
assert(nb == numel(f),'binshift:SignBins','B has %d bins but freq_hz has %d. Fix: pass the 12 bins in reconstruction order.',nb,numel(f));
K = nan(nt,nv);  KP = nan(nt,nv);  NB = zeros(nt,nv);
CT = nan(nb,nt,nv);  CB = CT;  PT = CT;  PB = CT;
[rt,ct] = ndgrid(cfg.top,cfg.cols);  [rb,cb] = ndgrid(cfg.bot,cfg.cols);
for v = 1:nv
    for t = 1:nt
        for j = 1:nb
            im = double(B(:,:,j,t,v));
            e = cfg.edge;
            border = [reshape(im(1:e,:),[],1); reshape(im(end-e+1:end,:),[],1); reshape(im(:,1:e),[],1); reshape(im(:,end-e+1:end),[],1)];
            thr = cfg.mult*max(border);
            [CT(j,t,v), PT(j,t,v)] = centroid(im(cfg.top,cfg.cols), rt, ct, thr, cfg.minpix);
            [CB(j,t,v), PB(j,t,v)] = centroid(im(cfg.bot,cfg.cols), rb, cb, thr, cfg.minpix);
        end
        use = ~isnan(CT(:,t,v)) & ~isnan(CB(:,t,v)) & abs(f(:)) >= cfg.fmin_khz - 1e-9;
        NB(t,v) = nnz(use);
        if NB(t,v) >= cfg.minbins
            m  = (CT(use,t,v) + CB(use,t,v))/2;   mp = (PT(use,t,v) + PB(use,t,v))/2;
            p = polyfit(f(use), m', 1);   K(t,v) = p(1);
            p = polyfit(f(use), mp', 1);  KP(t,v) = p(1);
        end
    end
end
k = K(:);  k = k(~isnan(k));  n = numel(k);
G.cfg = cfg;  G.f_khz = f;  G.K = K;  G.KP = KP;  G.NB = NB;  G.CT = CT;  G.CB = CB;
G.n = n;  G.mean = mean(k);  G.sd = std(k);
if n >= 2
    G.ci = G.mean + [-1 1]*tinv(0.975,n-1)*G.sd/sqrt(n);
else
    G.ci = [NaN NaN];
end
G.sign = sign(G.mean);
G.nsame = [nnz(sign(K(:,1)) == G.sign), nnz(sign(K(:,2)) == G.sign)];   % NaN k never counts
G.kp_meanabs = mean(abs(KP(~isnan(KP))));
G.rule1 = all(G.nsame >= cfg.nsame) && G.sign ~= 0;
G.rule2 = abs(G.mean) >= cfg.kmin && abs(G.mean) <= cfg.kmax && (G.ci(1) > 0 || G.ci(2) < 0);
G.rule3 = G.kp_meanabs < cfg.kpmax;
G.determined = G.rule1 && G.rule2 && G.rule3;
if G.determined, G.s = -G.sign; else, G.s = NaN; end
end

function [cr, cc] = centroid(w, rr, cc0, thr, minpix)
sel = w > thr;
if nnz(sel) >= minpix
    ww = w(sel).^2;
    cr = sum(rr(sel).*ww)/sum(ww);  cc = sum(cc0(sel).*ww)/sum(ww);
else
    cr = NaN;  cc = NaN;
end
end
