function lines = export_results(R, outdir)
%EXPORT_RESULTS  Write the results of one experiment to CSV and text files, and print a summary.
%
%   EXPORT_RESULTS(R)            writes into R.outDir/results
%   EXPORT_RESULTS(R, outdir)    writes into outdir
%   lines = EXPORT_RESULTS(...)  also returns the summary, one line per cell
%
%   Input   R, as built by three_phase_rl_experiment or loaded from results.mat
%
%   Files written
%     bounds.csv           for each d: rho^(d), sqrt(rho^(d)) in %, the solver
%                          residuals, the sampled check and the solve times
%     sdp_size.csv         the SDP sizes (variables, equalities, largest LMI,
%                          number of LMIs) and the solve times
%     summary.txt          the summary that is also printed to the screen
%   When closed loops were run, also
%     mpc_summary.csv      one row per initial condition: xi_0, theta_0, average
%                          cost, THD, switching per phase, relaxed steps
%     mpc_running_thd.csv  the running THD of every closed loop over time
%     mpc_states.csv       the full trajectory of the first run
%   When the switching law with V = h^(d) was run (R.hLaw), also
%     hlaw_summary.csv     the per-run table of mpc_summary.csv, for the switching law
%     hlaw_running_thd.csv the running THD of every closed loop of the switching law
%
%   Example (from examples/three_phase_rl)
%       load(fullfile('experiments', 'report', 'results', 'results.mat'));
%       export_results(R, tempdir);

if nargin < 2 || isempty(outdir)
    outdir = fullfile(R.outDir, 'results');
end
if ~exist(outdir, 'dir'), mkdir(outdir); end
par = R.par;
o   = [R.sos{:}];

% Bounds and SDP sizes.
T = table(R.d(:), R.rho(:), 100*R.thd(:), [o.rhoScaled].', [o.sosres].', [o.sosresRel].', ...
          ([o.sosres]./R.rho).', [o.minres].', [o.pinf].', [o.dinf].', [o.time].', [o.solvertime].', ...
          'VariableNames', {'d', 'rho', 'thd_percent', 'rho_scaled', 'sosres', 'sosres_rel', ...
          'sosres_over_rho', 'min_residual', 'mosek_pinf', 'mosek_dinf', 'solve_time_s', 'solver_time_s'});
writetable(T, fullfile(outdir, 'bounds.csv'));

S = R.sdpSize;
T = table([S.d].', [S.nVar].', [S.nEq].', [S.largestLMI].', [S.nLMI].', [o.time].', [o.solvertime].', ...
          'VariableNames', {'d', 'variables', 'equalities', 'largest_LMI', 'n_LMI', ...
          'solve_time_s', 'solver_time_s'});
writetable(T, fullfile(outdir, 'sdp_size.csv'));

% The closed-loop runs, if there were any.
if hasMPC(R)
    write_run_summary(R, R.mpc, R.mpcJbar, R.mpcTHD, R.mpcNsw, R.mpcFsw, fullfile(outdir, 'mpc_summary.csv'));
    write_running_thd(R.mpc, par.Ts, fullfile(outdir, 'mpc_running_thd.csv'));

    r  = R.mpc(1);
    kk = (0:par.Nsim - 1).';
    T  = table(kk, 1e3*par.Ts*kk, r.x(1, 1:end-1).', r.x(2, 1:end-1).', ...
               atan2(r.x(4, 1:end-1), r.x(3, 1:end-1)).', r.u(:), ...
               r.sw.states(1, :).', r.sw.states(2, :).', r.sw.states(3, :).', r.ell(:), ...
               'VariableNames', {'k', 'time_ms', 'xi_d', 'xi_q', 'theta', 'mode', 'ua', 'ub', 'uc', 'stage_cost'});
    writetable(T, fullfile(outdir, 'mpc_states.csv'));
end
if hasH(R)
    write_run_summary(R, R.hLaw, R.hLawJbar, R.hLawTHD, R.hLawNsw, R.hLawFsw, fullfile(outdir, 'hlaw_summary.csv'));
    write_running_thd(R.hLaw, par.Ts, fullfile(outdir, 'hlaw_running_thd.csv'));
end

% The summary.
lines = summary_lines(R);
fid = fopen(fullfile(outdir, 'summary.txt'), 'w');
fprintf(fid, '%s\n', lines{:});
fclose(fid);
fprintf('\n%s\n', lines{:});
fprintf('data written to %s\n', outdir);
end

% =========================================================================
function L = summary_lines(R)
% The lines of the summary, built once and used for both the screen and summary.txt.
par = R.par;  o = [R.sos{:}];  S = R.sdpSize;
L   = {};
L{end+1} = 'Certified average-cost lower bounds -- three-phase inverter with RL load';
L{end+1} = sprintf('generated %s', char(R.date));
L{end+1} = '';
L{end+1} = sprintf('experiment "%s"', R.name);
L{end+1} = sprintf('r = %g Ohm, L = %g H, Vbus = %g V, fe = %g Hz, Ts = %g s, iref = [%g %g] A', ...
                   par.r, par.L, par.Vbus, par.fe, par.Ts, par.iref);
L{end+1} = sprintf('region: %s', R.regionName);
L{end+1} = sprintf('n = %d, m = %d modes, n_g = %d, n_q = %d', R.sys.n, R.sys.m, R.ng, R.nq);
L{end+1} = '';
rc = R.regionCheck;
L{end+1} = '--- region check';
L{end+1} = sprintf('samples in X: %s;  compact, Archimedean: %s (||x|| <= R = %.4f);  ell in X.g: %s', ...
                   yesno(rc.samplesInX), yesno(rc.archimedean), rc.R, yesno(rc.ellInG > 0));
L{end+1} = sprintf('controlled invariant on %d samples: %d violations (worst margin %.3e)', ...
                   rc.invariance.nSamples, rc.invariance.nViolations, rc.invariance.worstMargin);
L{end+1} = '';
L{end+1} = '--- baseline [Do 2026]';
L{end+1} = sprintf('nu = %.4e  (eps_b = %.4f A, phi = %.4f)   sqrt(nu) = %.4f %%', ...
                   R.nu, R.nuInfo.eps_b, R.nuInfo.phi, 100*sqrt(R.nu));
L{end+1} = '';
L{end+1} = '--- certified bounds';
L{end+1} = sprintf('%-3s %-13s %-12s %-10s', 'd', 'rho^(d)', 'sqrt [%]', 'increment');
for i = 1:numel(R.d)
    inc = NaN;  if i > 1, inc = 100*(R.thd(i) - R.thd(i-1)); end
    L{end+1} = sprintf('%-3d %-13.6e %-12.4f %+.4f', R.d(i), R.rho(i), 100*R.thd(i), inc); %#ok<AGROW>
end
L{end+1} = sprintf('improvement over the baseline: x%.2f in rho, x%.2f in sqrt', ...
                   max(R.rho)/R.nu, max(R.thd)/sqrt(R.nu));
L{end+1} = '';
L{end+1} = sprintf('--- SDP size  (%d semidefinite constraints)', S(1).nLMI);
L{end+1} = sprintf('%-3s %10s %11s %13s %10s %11s', 'd', 'variables', 'equalities', 'largest LMI', ...
                   'time [s]', 'solver [s]');
for i = 1:numel(S)
    L{end+1} = sprintf('%-3d %10d %11d %6d x %-5d %10.2f %11.2f', S(i).d, S(i).nVar, S(i).nEq, ...
                       S(i).largestLMI, S(i).largestLMI, o(i).time, o(i).solvertime); %#ok<AGROW>
end
L{end+1} = '  time = solvesos call (YALMIP compilation + MOSEK); solver = MOSEK only';
L{end+1} = '';
L{end+1} = '--- solution quality (normalized problem)';
L{end+1} = sprintf('%-3s %-10s %-11s %-12s %-10s %-9s %-9s', 'd', 'sosres', 'sosres/rhoS', ...
                   'sosres/rho', 'minres', 'pinf', 'dinf');
for i = 1:numel(R.d)
    L{end+1} = sprintf('%-3d %-10.2e %-11.2e %-12.2e %-10.2e %-9.1e %-9.1e', R.d(i), o(i).sosres, ...
                       o(i).sosresRel, o(i).sosres/R.rho(i), o(i).minres, o(i).pinf, o(i).dinf); %#ok<AGROW>
end
L{end+1} = sprintf('max sosres/rhoS = %.2e (consistent units); max sosres/rho^(d) = %.2e (normalized residual over rho in original units)', ...
                   max([o.sosresRel]), max([o.sosres]./R.rho));
L{end+1} = sprintf('min sampled residual = %.2e (>= 0 confirms the certificates on the samples)', min([o.minres]));
if ~hasMPC(R)
    L{end+1} = '';
    L{end+1} = '--- no closed loops were run (nIC = 0)';
    return
end
L{end+1} = '';
L{end+1} = sprintf('--- FCS-MPC (N = %d, %s, %d steps, %d initial conditions)', par.N, ...
                   par.mpcBackend, par.Nsim, par.nIC);
L{end+1} = sprintf('THD  : min %.4f %%   mean %.4f %%   max %.4f %%', ...
                   100*min(R.mpcTHD), 100*mean(R.mpcTHD), 100*max(R.mpcTHD));
L{end+1} = sprintf('Jbar : min %.4e   mean %.4e   max %.4e', min(R.mpcJbar), mean(R.mpcJbar), max(R.mpcJbar));
L{end+1} = sprintf('relaxed steps (state constraint dropped): %d in total', sum([R.mpc.nRelax]));
L{end+1} = sprintf('f_sw : mean a/b/c = %.1f / %.1f / %.1f Hz, overall mean %.1f Hz (min %.1f, max %.1f)', ...
                   mean(R.mpcFsw, 1), mean(R.mpcFsw(:)), min(R.mpcFsw(:)), max(R.mpcFsw(:)));
L{end+1} = '       f_sw,p = n_p/(2 Nsim Ts), u_{-1} = [0 0 0], zero vector as [0 0 0] or [1 1 1]';
L{end+1} = sprintf('time : %.2f ms/step per run, %.0f s wall time (%d workers)', ...
                   mean([R.mpc.msStep]), R.tMPC, R.nWorkers);
L{end+1} = '';
L{end+1} = sprintf('--- bracket and gaps (using the largest order, d = %d)', R.d(end));
lb = R.thd(end);  rh = R.rho(end);
L{end+1} = sprintf('%.4f %%  <=  sqrt(rho*)  <=  %.4f %%', 100*lb, 100*min(R.mpcTHD));
L{end+1} = sprintf('best-run gap : %.4f %% in THD,  %.4e in average cost (min Jbar - rho)', ...
                   100*(min(R.mpcTHD) - lb), min(R.mpcJbar) - rh);
L{end+1} = sprintf('worst-run gap: %.4f %% in THD,  %.4e in average cost (max Jbar - rho)', ...
                   100*(max(R.mpcTHD) - lb), max(R.mpcJbar) - rh);
if ~hasH(R), return, end
L{end+1} = '';
L{end+1} = sprintf('--- switching law u = argmin_u h^(%d)(f_u(x)) s.t. f_u(x) in X (%d steps, %d initial conditions)', ...
                   R.hLawD, par.Nsim, par.nIC);
L{end+1} = '       h in original units, from the SOS certificate of order d; same initial conditions as the MPC';
L{end+1} = sprintf('THD  : min %.4f %%   mean %.4f %%   max %.4f %%', ...
                   100*min(R.hLawTHD), 100*mean(R.hLawTHD), 100*max(R.hLawTHD));
L{end+1} = sprintf('Jbar : min %.4e   mean %.4e   max %.4e', min(R.hLawJbar), mean(R.hLawJbar), max(R.hLawJbar));
L{end+1} = sprintf('relaxed steps (no admissible mode): %d in total', sum([R.hLaw.nRelax]));
L{end+1} = sprintf('f_sw : mean a/b/c = %.1f / %.1f / %.1f Hz, overall mean %.1f Hz (min %.1f, max %.1f)', ...
                   mean(R.hLawFsw, 1), mean(R.hLawFsw(:)), min(R.hLawFsw(:)), max(R.hLawFsw(:)));
L{end+1} = sprintf('time : %.3f ms/step per run, %.0f s wall time', mean([R.hLaw.msStep]), R.tHLaw);
L{end+1} = sprintf('gap to sqrt(rho^(%d)): best run %.4f %%, worst run %.4f %% in THD', R.d(end), ...
                   100*(min(R.hLawTHD) - lb), 100*(max(R.hLawTHD) - lb));
end

function write_run_summary(R, runs, Jbar, thd, nSw, fsw, file)
% One row per closed loop: initial condition, average cost, THD, switching
% per phase, relaxed steps and time per step.
T = table((1:R.par.nIC).', R.xi0(1, :).', R.xi0(2, :).', R.th0(:), Jbar(:), 100*thd(:), ...
          fsw(:, 1), fsw(:, 2), fsw(:, 3), mean(fsw, 2), nSw(:, 1), nSw(:, 2), nSw(:, 3), ...
          [runs.nRelax].', [runs.msStep].', ...
          'VariableNames', {'run', 'xi0_d', 'xi0_q', 'theta0', 'Jbar', 'thd_percent', ...
          'f_sw_a_Hz', 'f_sw_b_Hz', 'f_sw_c_Hz', 'f_sw_mean_Hz', 'n_sw_a', 'n_sw_b', 'n_sw_c', ...
          'n_relaxed_steps', 'ms_per_step'});
writetable(T, file);
end

function write_running_thd(runs, Ts, file)
% The running THD in percent of every closed loop, one column per run.
TH = zeros(numel(runs(1).Jrun), numel(runs));
for i = 1:numel(runs)
    TH(:, i) = 100*sqrt(runs(i).Jrun(:));
end
k = (1:size(TH, 1)).';
runNames = arrayfun(@(i) sprintf('run%d_thd_percent', i), 1:numel(runs), 'UniformOutput', false);
T = array2table([k, 1e3*Ts*k, TH], 'VariableNames', [{'k', 'time_ms'}, runNames]);
writetable(T, file);
end

function b = hasMPC(R)
b = isfield(R, 'mpc') && ~isempty(R.mpc);
end

function b = hasH(R)
b = isfield(R, 'hLaw') && ~isempty(R.hLaw);
end

function s = yesno(b)
if b, s = 'yes'; else, s = 'NO'; end
end
