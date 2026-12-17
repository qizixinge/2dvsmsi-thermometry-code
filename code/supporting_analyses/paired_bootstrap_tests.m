% Purpose: two-sided paired cluster-bootstrap tests for the two paired comparisons of the manuscript,
% computed from the archived statistics (no reconstruction or fitting is rerun):
%   T1  PFA-SOS minus Full-SOS common calibration coefficient (ms/degC);
%   T2  between-ROI coefficient of variation (CV) of the four per-ROI slopes, MIP minus SOS (percentage points),
%       separately for 2DVSMSI-PFA and 2DVSMSI-Full.
% Both use the archived cluster-bootstrap draws of statistics_analysis_final.m (bootstrap_indices: whole time
% points resampled with all four ROIs kept together; the same draws for the two members of a pair).
%   P = min(1, 2*min((#{stat* <= 0}+1)/(B+1), (#{stat* >= 0}+1)/(B+1))),  B = number of valid draws;
%   95% CI = 2.5th and 97.5th percentiles (MATLAB quantile).
% The specification (statistics, sidedness, acceptance checks) was fixed before any P value was computed:
% tests/PAIRED_TESTS_SPEC.md.  All three P values are reported whatever their size; no other test is run.
% Acceptance checks (the script stops with an error if one fails):
%   A1 the T1 difference and its CI equal the archived PAIR_DIFF and PAIR_CI;
%   A2 the four CVs equal the archived POOL.cv;
%   A3 every P is below 0.05 exactly when its 95% CI excludes zero;
%   A4 simulated data: rejection rate at 0.05 without a true difference, and with a planted difference
%      (true slope CV 30% versus 0%); both are written to the output, and the manuscript states the first.
%      Addendum (2026-12-16, after the P values were known; see the spec): the same kind of simulation for T1
%      (equal true common slopes of PFA and Full); its rejection rate is written to the output and stated in
%      the manuscript.  It uses random numbers drawn after those of the T2 simulation, which is unchanged.
% Reads output/results/statistics_results_final.mat (run statistics_analysis_final.m first).
% Output: output/results/numbers_paired_tests.tex and paired_tests_results.txt (project.results); reference copies
% are in results/.  Nothing in data/ or results/ is written.
here = fileparts(mfilename('fullpath')); root = fileparts(here);
addpath(root); addpath(here);
project = project_paths();
outdir = project.results;
if ~isfolder(outdir), mkdir(outdir); end

S = load(fullfile(project.results,'statistics_results_final.mat'),'loocv_cfg','bootstrap_indices','PAIR_DIFF','PAIR_CI','POOL','SEED','NB');
names = cellfun(@(c) c{3}, S.loocv_cfg, 'UniformOutput', false);
get = @(nm) S.loocv_cfg{strcmp(names,nm)};
c = get('PFA-SOS');  Yps = c{1}; Tp = c{2};
c = get('Full-SOS'); Yfs = c{1}; Tf = c{2};
c = get('PFA-MIP');  Ypm = c{1}; assert(isequal(c{2},Tp),'tests:Temp','PFA-MIP and PFA-SOS probe temperatures differ. Fix: check loocv_cfg.');
c = get('Full-MIP'); Yfm = c{1}; assert(isequal(c{2},Tf),'tests:Temp','Full-MIP and Full-SOS probe temperatures differ. Fix: check loocv_cfg.');
IX = double(S.bootstrap_indices);  NB = size(IX,2);
assert(NB == S.NB && size(IX,1) == size(Tp,1),'tests:Indices','bootstrap_indices does not match NB or the number of time points. Fix: rerun statistics_analysis_final.m.');

% ---- T1: PFA-SOS minus Full-SOS common coefficient -------------------------------------------------------
d0 = anc(Yps,Tp) - anc(Yfs,Tf);  bs = nan(NB,1);
for b = 1:NB
    ix = IX(:,b);
    if any(std(Tp(ix,:)) < 1e-6) || any(std(Tf(ix,:)) < 1e-6), continue; end
    bs(b) = anc(Yps(ix,:),Tp(ix,:)) - anc(Yfs(ix,:),Tf(ix,:));
end
T1 = summarize(d0, bs);
assert(abs(T1.stat - S.PAIR_DIFF) < 1e-10 && max(abs(T1.ci - S.PAIR_CI(:)')) < 1e-10, 'tests:A1', ...
    'A1 failed: the difference or its CI does not reproduce the archived PAIR_DIFF/PAIR_CI. Fix: check that statistics_results_final.mat is the committed file.');

% ---- T2: CV(MIP slopes) minus CV(SOS slopes), per variant ------------------------------------------------
pool_names = {S.POOL.name};
T2 = struct([]);  vname = {'PFA','Full'};  Ys = {Yps,Yfs};  Ym = {Ypm,Yfm};  TT = {Tp,Tf};
for v = 1:2
    cs = cvs(slopes(Ys{v},TT{v}));  cm = cvs(slopes(Ym{v},TT{v}));
    assert(abs(cs - S.POOL(strcmp(pool_names,[vname{v} '-SOS'])).cv) < 1e-10 && abs(cm - S.POOL(strcmp(pool_names,[vname{v} '-MIP'])).cv) < 1e-10, ...
        'tests:A2','A2 failed: a CV does not reproduce the archived POOL.cv. Fix: check loocv_cfg against POOL.');
    bs = nan(NB,1);
    for b = 1:NB
        ix = IX(:,b);
        if any(std(TT{v}(ix,:)) < 1e-6), continue; end
        bs(b) = cvs(slopes(Ym{v}(ix,:),TT{v}(ix,:))) - cvs(slopes(Ys{v}(ix,:),TT{v}(ix,:)));
    end
    r = summarize(cm - cs, bs);  r.cv_sos = cs;  r.cv_mip = cm;  r.name = vname{v};
    if isempty(T2), T2 = r; else, T2(v) = r; end
end
all_t = {T1, T2(1), T2(2)};
for q = 1:3
    t = all_t{q};
    assert((t.p < 0.05) == (t.ci(1) > 0 || t.ci(2) < 0), 'tests:A3', 'A3 failed: P and the 95%% CI disagree about zero. Fix: check summarize().');
end

% ---- A4: simulated data (T2 statistic), fixed seed -------------------------------------------------------
NSIM = 1500;  BSIM = 1000;  SIGMA = 0.20;  RHO_ROI = 0.4;  RHO_COMB = 0.5;  SLOPE = 0.42;
rng(S.SEED + 1);
null_rate = sim_rate(Tp, 0,  NSIM, BSIM, SIGMA, RHO_ROI, RHO_COMB, SLOPE);
power30   = sim_rate(Tp, 30, NSIM, BSIM, SIGMA, RHO_ROI, RHO_COMB, SLOPE);
RHO_ACQ = 0.3;   % noise correlation between the PFA and the Full scan of a time point (T1 simulation)
null_rate_pair = sim_rate_pair(Tp, Tf, NSIM, BSIM, SIGMA, RHO_ROI, RHO_ACQ, SLOPE);

% ---- report ----------------------------------------------------------------------------------------------
fid = fopen(fullfile(outdir,'paired_tests_results.txt'),'w');
assert(fid > 0,'tests:Fopen','Cannot open paired_tests_results.txt. Fix: close the file or wait for the sync client.');
for f = [1 fid]
    fprintf(f,'Paired cluster-bootstrap tests (archived draws: seed %d, %d replicates; two-sided)\n', S.SEED, NB);
    fprintf(f,'T1 PFA-SOS minus Full-SOS common coefficient: %.4f ms/degC, 95%% CI [%.4f, %.4f], P = %.4f (%d valid draws; %d <= 0, %d >= 0)\n', ...
        T1.stat, T1.ci, T1.p, T1.B, T1.n_le0, T1.n_ge0);
    for v = 1:2
        fprintf(f,'T2 %-4s CV MIP %.2f%% minus CV SOS %.2f%% = %.2f points, 95%% CI [%.2f, %.2f], P = %.5f (%d valid draws; %d <= 0, %d >= 0)\n', ...
            T2(v).name, T2(v).cv_mip, T2(v).cv_sos, T2(v).stat, T2(v).ci, T2(v).p, T2(v).B, T2(v).n_le0, T2(v).n_ge0);
    end
    fprintf(f,'A1-A3 passed.\n');
    fprintf(f,'A4 simulated data (%d data sets, %d draws each; noise SD %.2f ms, between-ROI noise correlation %.1f, SOS-MIP noise correlation %.1f, seed %d):\n', ...
        NSIM, BSIM, SIGMA, RHO_ROI, RHO_COMB, S.SEED+1);
    fprintf(f,'   rejection rate at 0.05 without a true difference: %.3f\n', null_rate);
    fprintf(f,'   rejection rate at 0.05 with true slope CV 30%% (MIP) versus 0%% (SOS): %.3f\n', power30);
    fprintf(f,'A4 addendum, T1 (same sizes and noise SD; PFA-Full noise correlation %.1f; equal true common slopes): rejection rate at 0.05: %.3f\n', RHO_ACQ, null_rate_pair);
end
fclose(fid);

fid = fopen(fullfile(outdir,'numbers_paired_tests.tex'),'w');
assert(fid > 0,'tests:Fopen','Cannot open numbers_paired_tests.tex. Fix: close the file or wait for the sync client.');
fprintf(fid,'%% GENERATED by code/supporting_analyses/paired_bootstrap_tests.m; do not edit.\n');
fprintf(fid,'%% TestPairPrel: relation and P value of the PFA-minus-Full coefficient difference; TestCvDiff/Lo/Hi/Prel: MIP-minus-SOS slope CV (points), 95%% CI and P;\n');
fprintf(fid,'%% TestNullRate/TestPower: rejection rates (%%) at 0.05 of the CV test in simulated data without and with a planted difference; TestNullRatePair: the same without a true\n');
fprintf(fid,'%% difference for the coefficient-difference test; TestSimNum/TestSimDraws: their sizes.  The Prel macros are for math mode, e.g. $P\\nTestPairPrel{}$.\n');
fprintf(fid,'\\newcommand{\\nTestPairPrel}{%s}\n', prel(T1.p));
for v = 1:2
    fprintf(fid,'\\newcommand{\\nTestCvDiff%s}{%.1f}\n', vname{v}, T2(v).stat);
    fprintf(fid,'\\newcommand{\\nTestCvDiffLo%s}{%.1f}\n', vname{v}, T2(v).ci(1));
    fprintf(fid,'\\newcommand{\\nTestCvDiffHi%s}{%.1f}\n', vname{v}, T2(v).ci(2));
    fprintf(fid,'\\newcommand{\\nTestCvPrel%s}{%s}\n', vname{v}, prel(T2(v).p));
end
fprintf(fid,'\\newcommand{\\nTestNullRate}{%.1f}\n', 100*null_rate);
fprintf(fid,'\\newcommand{\\nTestPower}{%.0f}\n', 100*power30);
fprintf(fid,'\\newcommand{\\nTestNullRatePair}{%.1f}\n', 100*null_rate_pair);
fprintf(fid,'\\newcommand{\\nTestSimNum}{%d}\n', NSIM);
fprintf(fid,'\\newcommand{\\nTestSimDraws}{%d}\n', BSIM);
fclose(fid);
fprintf('wrote %s\n', fullfile(outdir,'numbers_paired_tests.tex'));

% ==========================================================================================================
function r = summarize(stat0, bs)
bs = bs(~isnan(bs));  B = numel(bs);
r.stat = stat0;  r.ci = quantile(bs,[0.025 0.975]);  r.ci = r.ci(:)';  r.B = B;
r.n_le0 = sum(bs <= 0);  r.n_ge0 = sum(bs >= 0);
r.p = min(1, 2*min((r.n_le0+1)/(B+1), (r.n_ge0+1)/(B+1)));
end

function s = prel(p)
% relation and value as printed in the manuscript: 2 decimals from 0.10, 3 decimals below, "< 0.001" below 0.001
if p < 0.001, s = '<0.001';
elseif p < 0.0995, s = sprintf('=%.3f', p);
else, s = sprintf('=%.2f', p);
end
end

function mc = anc(Y,X)
% common slope with ROI-specific intercepts (same as statistics_analysis_final.m)
num = 0; den = 0;
for k = 1:size(Y,2)
    xb = mean(X(:,k)); yb = mean(Y(:,k));
    num = num + sum((X(:,k)-xb).*(Y(:,k)-yb)); den = den + sum((X(:,k)-xb).^2);
end
mc = num/den;
end

function sl = slopes(Y,X)
x = X - mean(X,1);  y = Y - mean(Y,1);
sl = sum(x.*y,1)./sum(x.^2,1);
end

function c = cvs(sl)
c = 100*std(sl)/abs(mean(sl));
end

function rate = sim_rate(T, cv_true_mip, nsim, B, sigma, rho_roi, rho_comb, slope)
% Data sets with the probe temperatures of the experiment: equal true slopes in all ROIs for SOS; for MIP, true slopes
% with between-ROI CV cv_true_mip (%).  Noise: SD sigma, correlation rho_roi between ROIs of a time point and rho_comb
% between the two combinations.  Each data set is tested with the T2 statistic and B cluster-bootstrap draws.
[n,K] = size(T);  x = T - mean(T,1);
L = chol(rho_roi*ones(K) + (1-rho_roi)*eye(K),'lower');
pat = [-1.2 -0.4 0.4 1.2];  pat = pat/std(pat);
ms = slope*ones(1,K);  mm = slope*(1 + cv_true_mip/100*pat);
nrej = 0;
for s = 1:nsim
    e0 = randn(n,K)*L';
    es = sqrt(rho_comb)*e0 + sqrt(1-rho_comb)*(randn(n,K)*L');
    em = sqrt(rho_comb)*e0 + sqrt(1-rho_comb)*(randn(n,K)*L');
    Ys = x.*ms + sigma*es;  Ym = x.*mm + sigma*em;
    ix = randi(n,n,B);
    Xb = reshape(T(ix,:),n,B,K);  xb = Xb - mean(Xb,1);  den = sum(xb.^2,1);
    Yb = reshape(Ys(ix,:),n,B,K);  ss = squeeze(sum(xb.*(Yb-mean(Yb,1)),1)./den);
    Yb = reshape(Ym(ix,:),n,B,K);  sm = squeeze(sum(xb.*(Yb-mean(Yb,1)),1)./den);
    ok = all(isfinite(ss),2) & all(isfinite(sm),2) & all(squeeze(den) > 1e-12,2);
    bs = 100*std(sm(ok,:),0,2)./abs(mean(sm(ok,:),2)) - 100*std(ss(ok,:),0,2)./abs(mean(ss(ok,:),2));
    Bv = numel(bs);
    p = min(1, 2*min((sum(bs <= 0)+1)/(Bv+1), (sum(bs >= 0)+1)/(Bv+1)));
    nrej = nrej + (p < 0.05);
end
rate = nrej/nsim;
end

function rate = sim_rate_pair(Tp, Tf, nsim, B, sigma, rho_roi, rho_acq, slope)
% Data sets with the probe temperatures of the two variants and the same true slope in every ROI of both.  Noise: SD
% sigma, correlation rho_roi between ROIs of a time point and rho_acq between the PFA and the Full scan.  Each data set
% is tested with the T1 statistic (difference of the common slopes) and B cluster-bootstrap draws.
[n,K] = size(Tp);
L = chol(rho_roi*ones(K) + (1-rho_roi)*eye(K),'lower');
nrej = 0;
for s = 1:nsim
    e0 = randn(n,K)*L';
    Yp = (Tp - mean(Tp,1))*slope + sigma*(sqrt(rho_acq)*e0 + sqrt(1-rho_acq)*(randn(n,K)*L'));
    Yf = (Tf - mean(Tf,1))*slope + sigma*(sqrt(rho_acq)*e0 + sqrt(1-rho_acq)*(randn(n,K)*L'));
    ix = randi(n,n,B);
    [mp, okp] = boot_common(Tp, Yp, ix);  [mf, okf] = boot_common(Tf, Yf, ix);
    bs = mp(okp & okf) - mf(okp & okf);  Bv = numel(bs);
    p = min(1, 2*min((sum(bs <= 0)+1)/(Bv+1), (sum(bs >= 0)+1)/(Bv+1)));
    nrej = nrej + (p < 0.05);
end
rate = nrej/nsim;
end

function [m, ok] = boot_common(T, Y, ix)
% common slope (ROI-specific intercepts) for every column of resampled time points ix
[n,B] = size(ix);  K = size(T,2);
Xb = reshape(T(ix,:),n,B,K);  xb = Xb - mean(Xb,1);
Yb = reshape(Y(ix,:),n,B,K);  yb = Yb - mean(Yb,1);
den = sum(xb.^2,1);
m = reshape(sum(sum(xb.*yb,1),3)./sum(den,3), B, 1);
ok = all(reshape(den,B,K) > 1e-12, 2);
end
