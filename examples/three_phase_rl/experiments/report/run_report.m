%% RUN_REPORT  The inverter experiment on the disk ||xi|| <= 1.3: the bounds
%  for every order d, and the closed loops of the FCS-MPC and the switching law.
%
%  One run produces the analytic baseline sqrt(nu), the certified bounds
%  sqrt(rho^(d)), the SDP sizes, the solver accuracy, the THD of both
%  controllers, the bracket and gaps, and the switching frequencies. The
%  output goes next to this script, to results/ and figures/.
%
%  The defaults are meant for quick runs, with d = 1..4 and 2000 steps per
%  closed loop, about two minutes in total. Orders up to 6 and 20000 steps are
%  set with
%      par = three_phase_rl_params('dList', 1:6, 'Nsim', 20000);
%  d = 6 alone takes several minutes, and the closed loops take about
%  30 x 20000 x 15 ms (2.5 h), divided by the number of parallel workers.
%
%  The figures can be redrawn from saved results with
%      load(fullfile('results', 'results.mat'));  make_figures(R)

clear; close all
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', '..', '..'));
setup_paths;

% Settings, e.g. three_phase_rl_params('Nsim', 20000, 'dList', 1:6).
par = three_phase_rl_params();

R = three_phase_rl_experiment(par, here);
