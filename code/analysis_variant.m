function v = analysis_variant()
% Resolve a single analysis tree, and verify the archived map before use.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'code','supporting_analyses'));
v.variant = getenv('VSMSI_VARIANT');
if isempty(v.variant), v.variant='uncorrected'; end   % main analysis
data = fullfile(root,'data');
mp = getenv('VSMSI_OUTPUT_DIR');
if isempty(mp), mp=fullfile(root,'output'); end
switch v.variant
    case 'corrected'
        v.s = 1; suffix = '_binshift'; v.paper = mp;
        expected = 'bd9b0191dd80384671451e751de5883e28fcb733f0a00da160131a204ae257ed';
    case 'uncorrected'
        v.s = 0; suffix = ''; v.paper = mp;
        expected = '62a9fac4e891deeb0d1126b6c63d208be0acf649c12842de532e333ae5ffc619';
    otherwise
        error('Set VSMSI_VARIANT to corrected or uncorrected.');
end
v.mpresults = fullfile(mp,'results');
v.mpfigures = fullfile(mp,'figures');
if ~v.s
    v.mpresults = fullfile(v.mpresults,v.variant);
    v.mpfigures = fullfile(v.mpfigures,v.variant);
end
v.results = v.mpresults;
v.figures = v.mpfigures;
base = getenv('VSMSI_REV_DIR');
if isempty(base), base=fullfile(mp,'supporting'); end
v.cache = fullfile(base,v.variant);
v.map = fullfile(data,['T2MAP_and_img4i_native100' suffix '.mat']);
v.repeat = fullfile(data,['rev_2b_blocks' suffix '.mat']);
v.noise = fullfile(data,['noise_dependence_summary' suffix '.mat']);
v.stats = fullfile(v.results,'statistics_results_final.mat');
v.map_sha256 = binshift_sha256(v.map);
fixmsg = ['Restore the archived ' v.variant ' map and check VSMSI_VARIANT.'];
assert(strcmp(expected,v.map_sha256),fixmsg);
x=load(v.map);
assert(strcmp(x.reconstruction_frame,'centered-fft-v1'),fixmsg);
if v.s
    p=binshift_params();
    assert(x.binshift_s==1 && strcmp(x.binshift_method,'kspace') && isequal(x.binshift_freq_hz(:),p.freq_hz(:)),fixmsg);
else
    assert(~any(startsWith(fieldnames(x),'binshift_')),fixmsg);
end
end
