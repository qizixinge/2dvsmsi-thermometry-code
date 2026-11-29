% Purpose: ROI-to-rod distances on each method's own image, ROI centre offsets between methods, a rule-defined
% near-rod ROI position sensitivity around both rod ends (two rule sets), and GRE evaluated at the 2DVSMSI ROI II
% positions.  Writes TBME/results/numbers_roi_position.tex (macros RoiDist*, RoiOffset*, Rpos*, GreAtTwo*) and
% roi_position_sensitivity.mat (candidate table) to VSMSI_REV_DIR (or ./out).
%
% PRE-SPECIFIED on 2026-11-29, before any candidate error was computed in this script:
%   Geometry.  Physical centred coordinates in mm (row = readout, column = phase encoding): native 100 grid
%   (index-51)*px_100, GRE 128 grid (index-65)*2.  Rod outline for the candidate rules = rod_128 as a rectangle
%   (rows -28..+52 mm, columns -6..+4 mm; 80 x 10 mm).  Probe-insertion marks and the gel crack come from the
%   Fig. 1 photograph registered to the rod (data/probe_marks_photo.csv; provenance in its header).
%   Rule set A (round F of the 2026-11-29 review): GRE window centre 4-14 mm from the rod outline, at the
%     relevant rod end (centre row <= -18 mm for the probe-III end, >= +42 mm for the probe-II end), centre within
%     15 mm of that end's probe hole (set A marks E and F); excluded if the GRE 3x3 window overlaps the rod_128
%     voxel box, the native 3x3 window overlaps the rod_100 voxel box, or either window overlaps the probe-hole disk.
%   Rule set B (independent Codex review): the whole 6 x 6 mm GRE window 4-14 mm from the rod outline (closed),
%     end = half plane of the rod midpoint, centre within 15 mm of the probe hole (set B: probe II = H7,
%     probe III = H5 = hole E), excluded if the GRE window touches or overlaps any of the twelve photo marks.
%   Both sets: excluded if the GRE or the native window touches or overlaps the gel crack (strip along the rod
%     axis beyond the probe-III end; csv kind = crack).  At each candidate PFA and Full use the same native voxel,
%     nearest to the GRE window centre.
%   Errors: GRE with the literature coefficient (anchor time point 1, test 6-9, as FarGre*); PRF-based PFA-SOS and
%     Full-SOS with the unchanged remote fwd coefficients (as FarRmse*Fwd*), all scored against the probe of that
%     rod end.  Reported: % of candidates where PFA, Full and both have a lower RMSE than GRE; medians.
%   Depth split (fixed in advance): distance from the window centre to the rod outline 4-8 mm (Near) vs
%     >8-14 mm (Far); in set B, centres further than 14 mm form a third bin (Out).
%   GRE at the 2DVSMSI ROI II positions: GRE 3x3 windows nearest to the PFA and Full ROI II centres; signal
%     fraction = TE 5 ms magnitude / median of the GRE ROI I and IV windows; spatial wrap = |raw neighbour phase
%     difference| > pi at any of the nine time points; errors with the pipeline 9-time-point temporal unwrapping and
%     with time point 2 removed before unwrapping (8 time points).
here = fileparts(mfilename('fullpath')); root = fileparts(here);
addpath(root); addpath(here);
project = project_paths();
outdir = getenv('VSMSI_REV_DIR'); if isempty(outdir), outdir = project.supporting; end
if ~isfolder(outdir), mkdir(outdir); end

R   = load(fullfile(project.data,'ROI_and_tempr_resolved.mat'));
S1f = load(fullfile(project.data,'T2MAP_and_img4i_native100.mat'),'T2MAPsos','reconstruction_frame');
G   = load(fullfile(project.data,'phaseMAPr_and_magmap.mat'),'phaseMAPr','magmap');
ST  = load(fullfile(project.results,'statistics_results_final.mat'),'FAR');
g   = analysis_geometry(R,S1f.reconstruction_frame);
gp  = gre_params(); lam = gp.lam; ALIT = 1e-8;
mk  = readtable(fullfile(project.data,'probe_marks_photo.csv'),'CommentStyle','#','TextType','string');
px  = g.px_100;  T2 = double(S1f.T2MAPsos);  ph = double(G.phaseMAPr);  mag = double(G.magmap);  n_tp = size(ph,3);
far = ST.FAR;
mfwd = [far(strcmp({far.variant},'PFA-SOS') & strcmp({far.scheme},'fwd')).slopes(1), ...
        far(strcmp({far.variant},'Full-SOS') & strcmp({far.scheme},'fwd')).slopes(1)];
M = struct('name',{},'val',{});
put = @(M,name,fmt,v) [M, struct('name',name,'val',sprintf(fmt,v))];

% ---- 1. ROI-to-rod distance on each method's own image (rod_dist rule of statistics_analysis_final.m)
meth = {'Pfa', g.pfa_roi, g.rod_100, px; 'Full', g.full_roi, g.rod_100, px; 'Gre', g.prf_roi, g.rod_128, [2 2]};
rn = {'I','II','III','IV'}; dall = [];
for m = 1:3
    for k = 1:4
        d = rod_dist(meth{m,2}(k,:), meth{m,3}, meth{m,4}, k);
        M = put(M, ['RoiDist' meth{m,1} rn{k}], '%.0f', d); dall(end+1) = round(d); %#ok<AGROW>
    end
end
M = put(M,'RoiDistAllMin','%d',min(dall)); M = put(M,'RoiDistAllMax','%d',max(dall));
% ---- 2. ROI centre offsets
n2mm = @(ij) (ij - 51).*px;  g2mm = @(ij) (ij - 65)*2;
pf = arrayfun(@(k) norm(n2mm(g.pfa_roi(k,:)) - n2mm(g.full_roi(k,:))), 1:4);
gap = [arrayfun(@(k) norm(g2mm(g.prf_roi(k,:)) - n2mm(g.pfa_roi(k,:))), 1:4), arrayfun(@(k) norm(g2mm(g.prf_roi(k,:)) - n2mm(g.full_roi(k,:))), 1:4)];
assert(max(pf) - min(pf) < 1e-12, 'rev:PfaFullOffset', 'PFA-Full offset differs between ROIs. Fix: report a range.');
M = put(M,'RoiOffsetPfaFull','%.1f',pf(1)); M = put(M,'RoiGapGreMin','%.1f',min(gap)); M = put(M,'RoiGapGreMax','%.1f',max(gap));

% ---- GRE and native signals (pipeline conventions: temporal unwrap, voxel mean reference, oil drift removed)
oil = logical(max(cat(3,R.oil1,R.oil2,R.oil3,R.oil4),[],3));
ds9 = gre_ds(ph, 1:n_tp, oil, lam);  t8 = [1 3:n_tp];  ds8 = gre_ds(ph, t8, oil, lam);
probe = {R.temprp1, R.temp1, R.temp3};
win  = @(V,c) squeeze(mean(V(c(1)-1:c(1)+1, c(2)-1:c(2)+1, :), [1 2]));
lit  = @(y,T) sqrt(mean(((y(6:9)-y(1))/ALIT - (T(6:9)-T(1))).^2));
fwd  = @(y,T,m) sqrt(mean(((y(6:9)-y(1))/m - (T(6:9)-T(1))).^2));

% ---- 3. candidates (rule sets A, B) around both rod ends
rodmm = [-28 52 -6 4];
rectdist = @(c,h,b) hypot(max([b(1)-(c(1)+h(1)), (c(1)-h(1))-b(2), 0]), max([b(3)-(c(2)+h(2)), (c(2)-h(2))-b(4), 0]));   % rectangle centre c, half size h, to box b
ptdist = @(p,b) hypot(max([b(1)-p(1), p(1)-b(2), 0]), max([b(3)-p(2), p(2)-b(4), 0]));
crk = mk(mk.kind=="crack",:);  crackbox = [crk.row_mm(1) crk.row_end_mm(1)];  crackbox = [sort(crackbox) crk.col_mm(1) crk.col_end_mm(1)];
idxbox = @(c, b) (c(1)+1 >= b(1) && c(1)-1 <= b(2) && c(2)+1 >= b(3) && c(2)-1 <= b(4));
hn = [1.5*px(1) 1.5*px(2)]; hg = [3 3];
endname = {'Two','Three'}; probe_id = [2 3]; endsel = {@(p) p(1) >= 42, @(p) p(1) <= -18};
C = struct('set',{},'end',{},'gre',{},'nat',{},'mm',{},'depth',{},'glit',{},'pfa',{},'full',{});
for set_ = 'AB'
    marks = mk(mk.set==string(set_) & mk.kind=="hole",:);
    for e = 1:2
        hp = marks(marks.probe==string(rn{probe_id(e)}),:); assert(height(hp)==1, 'rev:Probe', 'One probe hole per end and set expected. Fix: check data/probe_marks_photo.csv.');
        h = [hp.row_mm hp.col_mm hp.diam_mm/2];
        for i = 3:126, for j = 3:126
            p = g2mm([i j]); nij = round([51 + p(1)/px(1), 51 + p(2)/px(2)]); q = n2mm(nij);
            if norm(p - h(1:2)) > 15 + 1e-9, continue, end
            if set_ == 'A'
                dc = ptdist(p, rodmm); if dc < 4 - 1e-9 || dc > 14 + 1e-9 || ~endsel{e}(p), continue, end
                if idxbox([i j], g.rod_128) || idxbox(nij, g.rod_100), continue, end
                if rectdist(p,hg,[h(1) h(1) h(2) h(2)]) < h(3) || rectdist(q,hn,[h(1) h(1) h(2) h(2)]) < h(3), continue, end
            else
                gw = rectdist(p, hg, rodmm); if gw < 4 - 1e-8 || gw > 14 + 1e-8, continue, end
                if (p(1) - 12 > 0) ~= (e == 1), continue, end
                hit = false;
                for z = 1:height(marks), if rectdist(p,hg,[marks.row_mm(z)*[1 1] marks.col_mm(z)*[1 1]]) <= marks.diam_mm(z)/2 + 1e-9, hit = true; break, end, end
                if hit, continue, end
            end
            if rectdist(p,hg,crackbox) <= 1e-9 || rectdist(q,hn,crackbox) <= 1e-9, continue, end
            k = probe_id(e);
            yg = win(ds9,[i j]); yp = win(T2(:,:,:,1),nij); yf = win(T2(:,:,:,3),nij);
            C(end+1) = struct('set',set_,'end',e,'gre',[i j],'nat',nij,'mm',p,'depth',ptdist(p,rodmm), ...
                'glit',lit(yg,probe{1}(:,k)),'pfa',fwd(yp - mean(yp),probe{2}(:,k),mfwd(1)),'full',fwd(yf - mean(yf),probe{3}(:,k),mfwd(2))); %#ok<SAGROW>
        end, end
    end
end
pctr = @(x) round(100*mean(x));
bins = {'', @(d) true(size(d)); 'Near', @(d) d <= 8; 'Far', @(d) d > 8 & d <= 14; 'Out', @(d) d > 14};
for e = 1:2
    vals = struct();
    for set_ = 'AB'
        s = [C.set] == set_ & [C.end] == e; c = C(s); d = [c.depth];
        gl = [c.glit]; pa = [c.pfa]; fu = [c.full];
        assert(~isempty(c), 'rev:NoCandidates', 'No candidates for set %s, end %s. Fix: check the rules.', set_, endname{e});
        tag = ['Rule' set_ endname{e}];
        M = put(M,['RposMedGre' tag],'%.2f',median(gl)); M = put(M,['RposMedPfa' tag],'%.2f',median(pa)); M = put(M,['RposMedFull' tag],'%.2f',median(fu));
        for b = 1:size(bins,1)
            if strcmp(bins{b,1},'Out') && set_ == 'A', continue, end
            sel = bins{b,2}(d); nb = nnz(sel);
            M = put(M,['RposNum' tag bins{b,1}],'%d',nb);
            if nb == 0, w = [NaN NaN NaN]; M = [M struct('name',['RposPfaPct' tag bins{b,1}],'val','--'), struct('name',['RposFullPct' tag bins{b,1}],'val','--'), struct('name',['RposBothPct' tag bins{b,1}],'val','--')]; %#ok<AGROW>
            else
                w = [pctr(pa(sel) < gl(sel)), pctr(fu(sel) < gl(sel)), pctr(pa(sel) < gl(sel) & fu(sel) < gl(sel))];
                M = put(M,['RposPfaPct' tag bins{b,1}],'%d',w(1)); M = put(M,['RposFullPct' tag bins{b,1}],'%d',w(2)); M = put(M,['RposBothPct' tag bins{b,1}],'%d',w(3));
            end
            vals.(['b' num2str(b)])(set_ == 'AB',:) = [nb w];
        end
    end
    for b = 1:3   % ranges across the two rule sets (all, Near, Far)
        v = vals.(['b' num2str(b)]); tag = [endname{e} bins{b,1}];
        M = put(M,['RposNumMin' tag],'%d',min(v(:,1))); M = put(M,['RposNumMax' tag],'%d',max(v(:,1)));
        nm = {'Pfa','Full','Both'};
        for z = 1:3
            M = put(M,['Rpos' nm{z} 'PctMin' tag],'%d',min(v(:,1+z))); M = put(M,['Rpos' nm{z} 'PctMax' tag],'%d',max(v(:,1+z)));
        end
    end
end

% ---- 4. GRE at the 2DVSMSI ROI II positions
rem_ = [reshape(mag(g.prf_roi(1,1)-1:g.prf_roi(1,1)+1, g.prf_roi(1,2)-1:g.prf_roi(1,2)+1),[],1); reshape(mag(g.prf_roi(4,1)-1:g.prf_roi(4,1)+1, g.prf_roi(4,2)-1:g.prf_roi(4,2)+1),[],1)];
mref = median(rem_);
sw = false(size(mag));
for t = 1:n_tp
    p_ = ph(:,:,t); dr = abs(diff(p_,1,1)) > pi; dc = abs(diff(p_,1,2)) > pi;
    sw = sw | [dr; false(1,size(p_,2))] | [false(1,size(p_,2)); dr] | [dc, false(size(p_,1),1)] | [false(size(p_,1),1), dc];
end
pos = [g.pfa_roi(2,:); g.full_roi(2,:)]; res = zeros(2,7);
for v = 1:2
    c = round([65 + n2mm(pos(v,:))/2]);                                     % GRE voxel nearest the 2DVSMSI ROI II centre
    T = probe{1}(:,2); y9 = win(ds9,c); y8 = win(ds8,c); mw = mag(c(1)-1:c(1)+1, c(2)-1:c(2)+1)/mref;
    res(v,:) = [min(mw(:)), max(mw(:)), nnz(sw(c(1)-1:c(1)+1, c(2)-1:c(2)+1)), loo_rmse(y9,T), loo_rmse(y8,T(t8)), lit(y9,T), ...
                sqrt(mean(((y8(5:8)-y8(1))/ALIT - (T(6:9)-T(1))).^2))];
    fprintf('GRE at 2DVSMSI ROI II position %d -> GRE [%d %d]: signal %.2f-%.2f of remote, %d spatial-wrap voxels, cal %.2f / %.2f (9 / 8 tp), lit %.2f / %.2f\n', v, c, res(v,:));
end
M = put(M,'GreAtTwoMagMin','%.2f',min(res(:,1))); M = put(M,'GreAtTwoMagMax','%.2f',max(res(:,2)));
M = put(M,'GreAtTwoWrapMin','%d',min(res(:,3))); M = put(M,'GreAtTwoWrapMax','%d',max(res(:,3)));
M = put(M,'GreAtTwoCalNineMin','%.1f',min(res(:,4))); M = put(M,'GreAtTwoCalNineMax','%.1f',max(res(:,4)));
M = put(M,'GreAtTwoCalEightMin','%.1f',min(res(:,5))); M = put(M,'GreAtTwoCalEightMax','%.1f',max(res(:,5)));
M = put(M,'GreAtTwoLitNineMin','%.0f',min(res(:,6))); M = put(M,'GreAtTwoLitNineMax','%.0f',max(res(:,6)));
M = put(M,'GreAtTwoLitEightMin','%.1f',min(res(:,7))); M = put(M,'GreAtTwoLitEightMax','%.1f',max(res(:,7)));

% ---- output
save(fullfile(outdir,'roi_position_sensitivity.mat'),'C','res','mfwd','dall','gap','pf');
f_ = fullfile(project.results,'numbers_roi_position.tex'); fid = fopen(f_,'w');
for tries = 1:5, if fid > 0, break; end, pause(1); fid = fopen(f_,'w'); end
assert(fid > 0,'rev:Fopen','Cannot open numbers_roi_position.tex. Fix: close the file or wait for the sync client.');
fprintf(fid,'%% GENERATED by code/supporting_analyses/rev_roi_position_sensitivity.m; do not edit.\n');
fprintf(fid,'%% RoiDist<Pfa|Full|Gre><Roi>: ROI centre to rod outline on the method''s own image (mm); RoiOffset/RoiGap: ROI centre offsets (mm);\n');
fprintf(fid,'%% Rpos*: near-rod position sensitivity, Rule<A|B><Two|Three>[Near|Far|Out] (percent of candidates with lower RMSE than GRE, literature coefficient);\n');
fprintf(fid,'%% GreAtTwo*: GRE evaluated at the PFA and Full ROI II positions (ranges over the two positions).\n');
for i = 1:numel(M), fprintf(fid,'\\newcommand{\\n%s}{%s}\n', M(i).name, M(i).val); end
fclose(fid);
fprintf('wrote %s (%d macros), %d candidates\n', f_, numel(M), numel(C));
for set_ = 'AB', for e = 1:2
    s = [C.set] == set_ & [C.end] == e; c = C(s); d = [c.depth]; gl = [c.glit]; pa = [c.pfa]; fu = [c.full];
    fprintf('set %s end %-5s n=%3d | PFA %3.0f%% Full %3.0f%% both %3.0f%% | Near n=%3d PFA %3.0f%% Full %3.0f%% both %3.0f%% | Far n=%3d PFA %3.0f%% Full %3.0f%% both %3.0f%% | Out n=%3d | medians GRE %.2f PFA %.2f Full %.2f\n', ...
        set_, endname{e}, numel(c), 100*mean(pa<gl), 100*mean(fu<gl), 100*mean(pa<gl & fu<gl), ...
        nnz(d<=8), 100*mean(pa(d<=8)<gl(d<=8)), 100*mean(fu(d<=8)<gl(d<=8)), 100*mean(pa(d<=8)<gl(d<=8) & fu(d<=8)<gl(d<=8)), ...
        nnz(d>8 & d<=14), 100*mean(pa(d>8&d<=14)<gl(d>8&d<=14)), 100*mean(fu(d>8&d<=14)<gl(d>8&d<=14)), 100*mean(pa(d>8&d<=14)<gl(d>8&d<=14) & fu(d>8&d<=14)<gl(d>8&d<=14)), ...
        nnz(d>14), median(gl), median(pa), median(fu));
end, end

function ds = gre_ds(ph, tps, oil, lam)
u = permute(unwrap(permute(ph(:,:,tps),[3 1 2])),[2 3 1]); u = u - mean(u,3);
for t = 1:numel(tps), x = u(:,:,t); u(:,:,t) = x - mean(x(oil)); end
ds = -u/lam;
end
function r = loo_rmse(y, x)
n = numel(y); e = zeros(n,1);
for t = 1:n, tr = setdiff(1:n,t); b = polyfit(x(tr),y(tr),1); e(t) = (y(t)-b(2))/b(1) - x(t); end
r = sqrt(mean(e.^2));
end
function d = rod_dist(c, rod, PX, k)
% same rule as statistics_analysis_final.m (ROI centre to rod box; ROIs I/IV perpendicular, II/III nearest end or corner)
R1 = rod(1); R2 = rod(2); C1 = rod(3); C2 = rod(4); r = c(1); col = c(2);
if r>=R1 && r<=R2, dperp=min(abs(col-C1),abs(col-C2))*PX(2); if col>C1&&col<C2, dperp=0; end, else, dperp=NaN; end
corners=[R1 C1;R1 C2;R2 C1;R2 C2]; dcorner=min(hypot((corners(:,1)-r)*PX(1),(corners(:,2)-col)*PX(2)));
if col>=C1 && col<=C2, dend=min(abs(r-R1),abs(r-R2))*PX(1); if r>R1&&r<R2, dend=0; end, else, dend=NaN; end
if k==1||k==4, if ~isnan(dperp), d=dperp; else, d=dcorner; end
else, cd=[dcorner dend]; cd=cd(~isnan(cd)); d=min(cd); end
end
