% Purpose: ROI-to-rod distances on each method's own image, ROI centre offsets between methods, a rule-defined
% near-rod ROI position sensitivity around both rod ends (two rule sets), and GRE evaluated at the 2DVSMSI ROI II
% positions.  Writes output/results/numbers_roi_position.tex (macros RoiDist*, RoiOffset*, Rpos*, GreSigRoi*, GreAtTwo*) and
% roi_position_sensitivity.mat (candidate table) to VSMSI_REV_DIR (or ./out).
%
% PRE-SPECIFIED on 2026-11-29, before any candidate error was computed in this script:
%   Geometry.  Physical centred coordinates in mm (row = readout, column = phase encoding): native 100 grid
%   (index-51)*px_100, GRE 128 grid (index-65)*2.  Rod outline for the candidate rules = rod_128 as a rectangle
%   (rows -28..+52 mm, columns -6..+4 mm; 80 x 10 mm).  Probe-insertion marks and the gel crack come from the
%   Fig. 1 photograph registered to the rod (data/probe_marks_photo.csv; provenance in its header).
%   Rule set A (2026-11-29 position rule): GRE window centre 4-14 mm from the rod outline, at the
%     relevant rod end (centre row <= -18 mm for the probe-III end, >= +42 mm for the probe-II end), centre within
%     15 mm of that end's probe hole (set A marks E and F); excluded if the GRE 3x3 window overlaps the rod_128
%     voxel box, the native 3x3 window overlaps the rod_100 voxel box, or either window overlaps the probe-hole disk.
%   Rule set B (independent position rule): the whole 6 x 6 mm GRE window 4-14 mm from the rod outline (closed),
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
%
% CHANGED on 2026-11-30 (user decision of 2026-11-30, taken AFTER the results above had been seen; both rod ends are
% reported again):
%   Holes (stricter, both rule sets): excluded if the GRE or the native window touches or overlaps any hole mark of
%     either registration (all hole rows of set A and set B; touch = rectangle-to-mark-centre distance <= radius).
%     This replaces the target-hole test of rule set A and the GRE-only all-marks test of rule set B.
%   Streak (both rule sets): a diagonal streak of loosened gel (probably from fiber insertion) beside the probe-II end (csv kind = streak; segment
%     (41,5)-(56,13) mm, half-width 1.5 mm, traced on Fig. 1 with an AI tool (OpenAI Codex) and checked by the first author); excluded if the GRE or native window comes within
%     1.5 mm of the segment.
%   Damaged band (both rule sets): the gel in front of the probe-III end face cracked along the axis; the band of rod
%     width from the end face to the phantom edge (rows -80..-28 mm, columns -6..+4 mm; csv kind = damage) is
%     excluded if the GRE or native window touches or overlaps it.  This replaces the narrow crack strip (which lies
%     inside the band; the crack row stays in the csv for provenance).
%   All other rule criteria (distance rules, end selection, <= 15 mm from the target probe-hole centre, nearest native
%     voxel) are unchanged.
% ADDED on 2026-11-30, POST HOC (defined after the distance-grouped results had been seen):
%   GRE signal grouping: GRE signal fraction = mean of the GRE magnitude map (magmap) over the GRE 3x3 window /
%     median of the archived GRE ROI I and IV 3x3 windows (mref, as in section 4); bins < 0.25, 0.25 to < 0.5, >= 0.5
%     (thresholds written down before the grouping was computed).  Macros GreSigRoi<I..IV> give the archived ROIs.
%   Probe-hole distance split: window centre to target probe-hole centre <= 10 mm (HoleNear) vs > 10 mm (HoleFar).
%   Medians per distance and signal bin: RposMed<Gre|Pfa|Full><tag><bin> (RMSE, degC) and RposMedDiff<Pfa|Full>
%     <tag><bin> = median of the paired difference GRE RMSE minus PFA / Full RMSE (degC).
%   The unused cross-rule-set range macros (RposNumMin*, Rpos*PctMin/Max*) were removed.
here = fileparts(mfilename('fullpath')); root = fileparts(here);
addpath(root); addpath(here);
project = project_paths();
vpaths=analysis_variant(); outdir=vpaths.cache;
if ~isfolder(outdir), mkdir(outdir); end
if ~isfolder(outdir), mkdir(outdir); end

R   = load(fullfile(project.data,'ROI_and_tempr_resolved.mat'));
S1f = load(project.variant.map,'T2MAPsos','reconstruction_frame');
G   = load(fullfile(project.data,'phaseMAPr_and_magmap.mat'),'phaseMAPr','magmap');
ST  = analysis_stats(project,'FAR');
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

% ---- GRE signal reference (moved here 2026-11-30): median magnitude of the archived GRE ROI I and IV 3x3 windows
gwin = @(c) mag(c(1)-1:c(1)+1, c(2)-1:c(2)+1);
mref = median([reshape(gwin(g.prf_roi(1,:)),[],1); reshape(gwin(g.prf_roi(4,:)),[],1)]);
for k = 1:4, M = put(M, ['GreSigRoi' rn{k}], '%.2f', mean(gwin(g.prf_roi(k,:)),'all')/mref); end

% ---- 3. candidates (rule sets A, B) around both rod ends
rodmm = [-28 52 -6 4];
rectdist = @(c,h,b) hypot(max([b(1)-(c(1)+h(1)), (c(1)-h(1))-b(2), 0]), max([b(3)-(c(2)+h(2)), (c(2)-h(2))-b(4), 0]));   % rectangle centre c, half size h, to box b
ptdist = @(p,b) hypot(max([b(1)-p(1), p(1)-b(2), 0]), max([b(3)-p(2), p(2)-b(4), 0]));
idxbox = @(c, b) (c(1)+1 >= b(1) && c(1)-1 <= b(2) && c(2)+1 >= b(3) && c(2)-1 <= b(4));
hall = mk(mk.kind=="hole",:);  hall = [hall.row_mm hall.col_mm hall.diam_mm/2];            % hole marks of both registrations
stk = mk(mk.kind=="streak",:); assert(height(stk)==1, 'rev:Streak', 'One streak row expected. Fix: check data/probe_marks_photo.csv.');
seg = [stk.row_mm stk.col_mm; stk.row_end_mm stk.col_end_mm]; stk_hw = stk.diam_mm/2;
dmg = mk(mk.kind=="damage",:); assert(height(dmg)==1, 'rev:Damage', 'One damage row expected. Fix: check data/probe_marks_photo.csv.');
band = [sort([dmg.row_mm dmg.row_end_mm]) sort([dmg.col_mm dmg.col_end_mm])];
hn = [1.5*px(1) 1.5*px(2)]; hg = [3 3];
endname = {'Two','Three'}; probe_id = [2 3]; endsel = {@(p) p(1) >= 42, @(p) p(1) <= -18};
nexcl = zeros(2,2,3);   % set x end x {hole, streak, band}: windows removed by the 2026-11-30 exclusions (first that applies)
C = struct('set',{},'end',{},'gre',{},'nat',{},'mm',{},'depth',{},'sig',{},'hdist',{},'glit',{},'pfa',{},'full',{});
Cstk = C;               % windows removed only by the streak rule, scored for the NoStreak macros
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
            else
                gw = rectdist(p, hg, rodmm); if gw < 4 - 1e-8 || gw > 14 + 1e-8, continue, end
                if (p(1) - 12 > 0) ~= (e == 1), continue, end
            end
            % 2026-11-30 exclusions, both rule sets, GRE and native window
            if any(arrayfun(@(z) rectdist(p,hg,hall(z,[1 1 2 2])) <= hall(z,3) + 1e-9 || rectdist(q,hn,hall(z,[1 1 2 2])) <= hall(z,3) + 1e-9, 1:size(hall,1)))
                nexcl(set_-'A'+1,e,1) = nexcl(set_-'A'+1,e,1) + 1; continue
            end
            onstk = rectseg(p,hg,seg(1,:),seg(2,:)) <= stk_hw + 1e-9 || rectseg(q,hn,seg(1,:),seg(2,:)) <= stk_hw + 1e-9;
            if onstk, nexcl(set_-'A'+1,e,2) = nexcl(set_-'A'+1,e,2) + 1; end
            if rectdist(p,hg,band) <= 1e-9 || rectdist(q,hn,band) <= 1e-9
                if ~onstk, nexcl(set_-'A'+1,e,3) = nexcl(set_-'A'+1,e,3) + 1; end
                continue
            end
            k = probe_id(e);
            yg = win(ds9,[i j]); yp = win(T2(:,:,:,1),nij); yf = win(T2(:,:,:,3),nij);
            r = struct('set',set_,'end',e,'gre',[i j],'nat',nij,'mm',p,'depth',ptdist(p,rodmm), ...
                'sig',mean(gwin([i j]),'all')/mref,'hdist',norm(p - h(1:2)), ...
                'glit',lit(yg,probe{1}(:,k)),'pfa',fwd(yp - mean(yp),probe{2}(:,k),mfwd(1)),'full',fwd(yf - mean(yf),probe{3}(:,k),mfwd(2)));
            if onstk, Cstk(end+1) = r; else, C(end+1) = r; end %#ok<SAGROW>
        end, end
    end
end
pctr = @(x) round(100*mean(x));
% bins: name, selector f(depth, signal fraction, distance to the target hole centre), medians reported (1/0)
bins = {'',         @(d,s,hd) true(size(d)),     1;
        'Near',     @(d,s,hd) d <= 8,            1;
        'Far',      @(d,s,hd) d > 8 & d <= 14,   1;
        'Out',      @(d,s,hd) d > 14,            1;
        'SigLow',   @(d,s,hd) s < 0.25,          1;
        'SigMid',   @(d,s,hd) s >= 0.25 & s < 0.5, 1;
        'SigHigh',  @(d,s,hd) s >= 0.5,          1;
        'HoleNear', @(d,s,hd) hd <= 10,          0;
        'HoleFar',  @(d,s,hd) hd > 10,           0};
for e = 1:2
    for set_ = 'AB'
        s = [C.set] == set_ & [C.end] == e; c = C(s); d = [c.depth]; sg = [c.sig]; hd = [c.hdist];
        gl = [c.glit]; pa = [c.pfa]; fu = [c.full];
        assert(~isempty(c), 'rev:NoCandidates', 'No candidates for set %s, end %s. Fix: check the rules.', set_, endname{e});
        tag = ['Rule' set_ endname{e}];
        for b = 1:size(bins,1)
            if strcmp(bins{b,1},'Out') && set_ == 'A', continue, end
            sel = bins{b,2}(d,sg,hd); nb = nnz(sel); bt = [tag bins{b,1}];
            M = put(M,['RposNum' bt],'%d',nb);
            if nb == 0
                for z = {'PfaPct','FullPct','BothPct'}, M = [M struct('name',['Rpos' z{1} bt],'val','--')]; end %#ok<AGROW>
            else
                M = put(M,['RposPfaPct' bt],'%d',pctr(pa(sel) < gl(sel))); M = put(M,['RposFullPct' bt],'%d',pctr(fu(sel) < gl(sel)));
                M = put(M,['RposBothPct' bt],'%d',pctr(pa(sel) < gl(sel) & fu(sel) < gl(sel)));
            end
            if bins{b,3}
                nm = {'MedGre','MedPfa','MedFull','MedDiffPfa','MedDiffFull'};
                if nb == 0
                    for z = 1:5, M = [M struct('name',['Rpos' nm{z} bt],'val','--')]; end %#ok<AGROW>
                else
                    v = [median(gl(sel)) median(pa(sel)) median(fu(sel)) median(gl(sel)-pa(sel)) median(gl(sel)-fu(sel))];
                    for z = 1:5, M = put(M,['Rpos' nm{z} bt],'%.2f',v(z)); end
                end
            end
        end
    end
end
% Probe-II end without the streak exclusion (hole and band rules unchanged); the streak lies at that end only
assert(~isempty(Cstk) && all([Cstk.end] == 1), 'rev:StreakEnd', 'Streak-only windows expected at the probe-II end only. Fix: check the streak row in data/probe_marks_photo.csv.');
for set_ = 'AB'
    c = [C([C.set] == set_ & [C.end] == 1), Cstk([Cstk.set] == set_)]; bt = ['Rule' set_ 'TwoNoStreak'];
    M = put(M,['RposNum' bt],'%d',numel(c));
    M = put(M,['RposPfaPct' bt],'%d',pctr([c.pfa] < [c.glit])); M = put(M,['RposFullPct' bt],'%d',pctr([c.full] < [c.glit]));
end

% ---- 4. GRE at the 2DVSMSI ROI II positions
% mref: GRE signal reference computed before section 3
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
save(fullfile(project.results,'roi_position_sensitivity.mat'),'C','res','mfwd','dall','gap','pf','mref','nexcl','Cstk');
f_ = fullfile(project.results,'numbers_roi_position.tex'); fid = fopen(f_,'w');
for tries = 1:5, if fid > 0, break; end, pause(1); fid = fopen(f_,'w'); end
assert(fid > 0,'rev:Fopen','Cannot open numbers_roi_position.tex. Fix: close the file or wait for the sync client.');
fprintf(fid,'%% GENERATED by code/supporting_analyses/rev_roi_position_sensitivity.m; do not edit.\n');
fprintf(fid,'%% RoiDist<Pfa|Full|Gre><Roi>: ROI centre to rod outline on the method''s own image (mm); RoiOffset/RoiGap: ROI centre offsets (mm);\n');
fprintf(fid,'%% Rpos*: near-rod position sensitivity, Rule<A|B><Two|Three>[Near|Far|Out|SigLow|SigMid|SigHigh|HoleNear|HoleFar|NoStreak] (n; percent of candidates with lower RMSE than GRE,\n');
fprintf(fid,'%%   literature coefficient; RposMed*: median RMSE and median paired difference GRE minus PFA/Full, degC); GreSigRoi*: GRE signal fraction of the archived GRE ROIs;\n');
fprintf(fid,'%% GreAtTwo*: GRE evaluated at the PFA and Full ROI II positions (ranges over the two positions).\n');
for i = 1:numel(M), fprintf(fid,'\\newcommand{\\n%s}{%s}\n', M(i).name, M(i).val); end
fclose(fid);
fprintf('wrote %s (%d macros), %d candidates\n', f_, numel(M), numel(C));
for set_ = 'AB', for e = 1:2
    s = [C.set] == set_ & [C.end] == e; c = C(s); d = [c.depth]; sg = [c.sig]; hd = [c.hdist]; gl = [c.glit]; pa = [c.pfa]; fu = [c.full];
    fprintf('set %s end %-5s n=%3d (removed: hole %d, streak %d, band %d) | medians GRE %.2f PFA %.2f Full %.2f\n', set_, endname{e}, numel(c), ...
        nexcl(set_-'A'+1,e,1), nexcl(set_-'A'+1,e,2), nexcl(set_-'A'+1,e,3), median(gl), median(pa), median(fu));
    for b = 1:size(bins,1)
        sel = bins{b,2}(d,sg,hd);
        fprintf('   %-8s n=%3d  PFA %3.0f%%  Full %3.0f%%  med GRE-PFA %6.2f  GRE-Full %6.2f\n', bins{b,1}, nnz(sel), ...
            100*mean(pa(sel)<gl(sel)), 100*mean(fu(sel)<gl(sel)), median(gl(sel)-pa(sel)), median(gl(sel)-fu(sel)));
    end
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
function d = rectseg(c, h, a, b)
% distance between the axis-aligned rectangle (centre c, half size h) and the segment a-b; 0 if they intersect
lo = c - h; hi = c + h; v = b - a; t0 = 0; t1 = 1; inside = true;
for k = 1:2   % Liang-Barsky clipping of the segment against the rectangle
    for pq = [-v(k), a(k) - lo(k); v(k), hi(k) - a(k)]'
        if pq(1) == 0, if pq(2) < 0, inside = false; end
        elseif pq(1) < 0, t0 = max(t0, pq(2)/pq(1));
        else, t1 = min(t1, pq(2)/pq(1));
        end
    end
end
if inside && t0 <= t1, d = 0; return, end
P = [lo; lo(1) hi(2); hi(1) lo(2); hi]; dc = zeros(1,4);
for z = 1:4, t = max(0, min(1, dot(P(z,:) - a, v)/dot(v,v))); dc(z) = norm(P(z,:) - (a + t*v)); end
pr = @(p) hypot(max([lo(1)-p(1), p(1)-hi(1), 0]), max([lo(2)-p(2), p(2)-hi(2), 0]));
d = min([dc pr(a) pr(b)]);
end
