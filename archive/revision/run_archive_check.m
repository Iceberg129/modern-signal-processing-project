function run_archive_check(out)
% Rerun all five unmodified legacy experiments without touching archived files.
here=fileparts(mfilename('fullpath')); base=fullfile(here,'..','matlab_sim');
addpath(base,fullfile(base,'src'),fullfile(base,'experiments'));
if nargin<1, out=fullfile(here,'rerun','legacy_check'); end
if ~exist(out,'dir'), mkdir(out); end
if exist('OCTAVE_VERSION','builtin')
    save_default_options('-mat7-binary','local');
    compat=fullfile(here,'octave_compat');
    addpath(compat); cleanup=onCleanup(@() rmpath(compat)); %#ok<NASGU>
end
cfg=config_params(); cfg.paths.results=out;
exp1_echo_ddc(cfg); exp2_clutter_suppression(cfg); exp3_highres_spec(cfg);
exp4_mc_stats(cfg); exp5_uav_vs_bird(cfg);
end
