% Run the final statistics and the complete set of paper analyses.
% Run with a display. Statistics clears the base workspace and changes cwd.
root=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'code'),fullfile(root,'code','supporting_analyses'));
statistics_analysis_final;
close all;
rev_gre_timepoint_residual;
rev_gre_calibration_sensitivity;
rev_roi_position_sensitivity;
paired_bootstrap_tests;
paper_figure;
calibration_figures;
