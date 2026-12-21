function R = three_phase_rl_experiment(par, outDir)
%THREE_PHASE_RL_EXPERIMENT  Run one inverter experiment: region check, bounds, SDP sizes, closed loops, files and figures.
%
%   R = THREE_PHASE_RL_EXPERIMENT(par, outDir)
%
%   This is the pipeline behind every run script in experiments/; the scripts
%   differ only in the settings they pass. For one set of parameters it
%     1. builds the system and the region (three_phase_rl_system,
%        three_phase_rl_region) and checks the region with check_region,
%     2. computes the analytic baseline sqrt(nu),
%     3. solves the SOS bound for every order in par.dList,
%     4. counts the SDP sizes (variables, equalities, largest LMI),
%     5. runs par.nIC closed loops of the FCS-MPC, in parallel if allowed,
%        and, if par.hLaw is true, as many closed loops of the switching law
%        with V = h^(d) for the largest d, from the same initial conditions.
%        With par.nIC = 0 this step is skipped.
%     6. saves R to outDir/results/results.mat, writes the CSV files and the
%        summary there, and draws the figures into outDir/figures/.
%   Each experiment writes only to its own folder; the run scripts pass the
%   folder they are in. With par.parallel, a parallel pool is started if none
%   is open, and it is left open for later runs.
%
%   Inputs
%     par     settings from three_phase_rl_params
%     outDir  the experiment's folder (created if needed). Its last part is
%             the experiment's name, e.g. .../experiments/report
%   Output
%     R       everything computed (the struct saved to results.mat)
%
%   Example
%       par = three_phase_rl_params('dList', 1:2, 'nIC', 0);
%       R = three_phase_rl_experiment(par, fullfile(tempdir, 'quick_test'));

[~, name, ext] = fileparts(outDir);
name = [name ext];                               % keep a dot in names like Dxi_1.3
R = struct('par', par, 'name', name, 'outDir', outDir, 'date', datetime('now'));
fprintf('\n===== experiment "%s" =====\n', name);

% 1. The problem, and a check that the region meets the assumptions.
[sys, ell] = three_phase_rl_system(par);
[X, Xmpc, sys.scale] = three_phase_rl_region(par.region, ell);
check_problem(sys, X, ell, par.dList);
R.sys = sys;  R.region = par.region;  R.regionName = Xmpc.name;
R.ng  = numel(X.g);   R.nq = numel(X.q);
fprintf('n = %d, m = %d, n_g = %d, n_q = %d\n', sys.n, sys.m, R.ng, R.nq);
R.regionCheck = check_region(sys, X, ell);       % stops here if the region is unusable

% 2. The analytic baseline.
[R.nu, R.nuInfo] = three_phase_rl_baseline(par);
fprintf('baseline: nu = %.4e, sqrt(nu) = %.3f %%\n\n', R.nu, 100*sqrt(R.nu));

% 3. The SOS lower bounds, one SDP per order. The region was just checked,
%    so the SDP function does not need to check it again for every d.
R.d   = par.dList;
R.sos = cell(size(R.d));
sosOpts = struct('solver', par.sdpSolver, 'verbose', par.verboseSDP, 'checkRegion', false);
for i = 1:numel(R.d)
    R.sos{i} = sos_one_step_lower_bound(sys, X, ell, R.d(i), sosOpts);
    R.sos{i}.regionCheck = R.regionCheck;
end
R.rho = cellfun(@(o) o.rho, R.sos);
R.thd = sqrt(R.rho);
fprintf('\n%-3s %-13s %-9s %-10s %-10s %-10s %-9s %s\n', 'd', 'rho^(d)', 'sqrt [%]', ...
        'sosresRel', 'minres', 'pinf/dinf', 'time [s]', 'status');
for i = 1:numel(R.d)
    o = R.sos{i};
    fprintf('%-3d %-13.6e %-9.4f %-10.2e %-10.2e %.0e/%.0e %-9.2f %s\n', R.d(i), o.rho, ...
            100*R.thd(i), o.sosresRel, o.minres, o.pinf, o.dinf, o.time, o.info);
end

% 4. The SDP sizes.
R.sdpSize = one_step_sdp_size(sys, X, ell, R.d);

% 5. The closed loops. The initial conditions are drawn uniformly from the
%    region and depend only on par.seed; the global random number generator
%    is restored after the draw. Each run builds its own controller, as
%    parfor requires.
R.nIC = par.nIC;
if par.nIC > 0
    rngState = rng;
    rng(par.seed);
    X0    = Xmpc.sample(par.nIC);
    rng(rngState);
    R.xi0 = X0(1:2, :);
    R.th0 = mod(atan2(X0(4, :), X0(3, :)), 2*pi);

    R.usePar = par.parallel && ~isempty(ver('parallel'));
    if R.usePar
        pool = gcp('nocreate');
        if isempty(pool)
            if isempty(par.nWorkers), pool = parpool; else, pool = parpool(par.nWorkers); end
        end
        R.nWorkers = pool.NumWorkers;
    else
        R.nWorkers = 1;
    end
    fprintf('\nFCS-MPC: N = %d, %s, %d steps, %d initial conditions, %d worker(s)\n', ...
            par.N, par.mpcBackend, par.Nsim, par.nIC, R.nWorkers);

    nIC = par.nIC;  runs = cell(1, nIC);
    mpcOpts = struct('backend', par.mpcBackend);
    simOpts = struct('verbose', double(par.verboseMPC >= 2), 'printEvery', par.printEvery);
    tMPC = tic;
    if R.usePar
        parfor i = 1:nIC
            runs{i} = one_run(sys, Xmpc, ell, par, mpcOpts, simOpts, X0(:, i), i);
        end
    else
        for i = 1:nIC
            runs{i} = one_run(sys, Xmpc, ell, par, mpcOpts, simOpts, X0(:, i), i);
        end
    end
    R.tMPC    = toc(tMPC);
    R.mpc     = [runs{:}];
    R.mpcJbar = [R.mpc.Jbar];
    R.mpcTHD  = sqrt(R.mpcJbar);
    [R.mpcNsw, R.mpcFsw] = switch_counts(R.mpc);
    fprintf('%d runs in %.0f s wall time\n', nIC, R.tMPC);

    % The switching law with V = h^(d) for the largest d (in original units),
    % from the same initial conditions.
    if isfield(par, 'hLaw') && par.hLaw
        o = R.sos{end};
        V = o.h;
        R.hLawD = o.d;
        fprintf('\nSwitching law from h^(%d): %d steps, %d initial conditions\n', ...
                o.d, par.Nsim, par.nIC);
        hruns = cell(1, nIC);
        tH = tic;
        if R.usePar
            parfor i = 1:nIC
                hruns{i} = one_h_run(sys, X, ell, par, V, simOpts, X0(:, i), i);
            end
        else
            for i = 1:nIC
                hruns{i} = one_h_run(sys, X, ell, par, V, simOpts, X0(:, i), i);
            end
        end
        R.tHLaw    = toc(tH);
        R.hLaw     = [hruns{:}];
        R.hLawJbar = [R.hLaw.Jbar];
        R.hLawTHD  = sqrt(R.hLawJbar);
        [R.hLawNsw, R.hLawFsw] = switch_counts(R.hLaw);
        fprintf('%d runs in %.0f s wall time\n', nIC, R.tHLaw);
    end
end

% 6. Save, export and draw.
resDir = fullfile(outDir, 'results');
if ~exist(resDir, 'dir'), mkdir(resDir); end
save(fullfile(resDir, 'results.mat'), 'R', '-v7.3');
export_results(R, resDir);
make_figures(R, fullfile(outDir, 'figures'));
end

% =========================================================================
function r = one_h_run(sys, X, ell, par, V, simOpts, x0, i)
% One closed loop of the switching law u = argmin_u V(f_u(x)) with V = h^(d).
ctrl = switching_law(sys, X, V, struct('ell', ell));
simOpts.tag = sprintf('[h IC %2d]', i);
r = simulate_closed_loop(sys, ell, ctrl, x0, par.Nsim, simOpts);
r.sw  = three_phase_rl_switching(r.u, sys, par.Ts);
r.THD = sqrt(r.Jbar);
if par.verboseMPC >= 1
    fprintf('  h IC %2d  THD = %7.4f %%  f_sw = %4.0f Hz  relaxed %d  %5.3f ms/step\n', ...
            i, 100*r.THD, r.sw.fsw, r.nRelax, r.msStep);
end
end

function r = one_run(sys, Xmpc, ell, par, mpcOpts, simOpts, x0, i)
% One closed loop of the FCS-MPC: build the controller, simulate, and count
% the switching.
ctrl = fcs_mpc(sys, Xmpc, ell, par.N, mpcOpts);
simOpts.tag = sprintf('[IC %2d]', i);
r = simulate_closed_loop(sys, ell, ctrl, x0, par.Nsim, simOpts);
r.sw  = three_phase_rl_switching(r.u, sys, par.Ts);
r.THD = sqrt(r.Jbar);
if par.verboseMPC >= 1
    fprintf('  IC %2d  THD = %7.4f %%  f_sw = %4.0f Hz  relaxed %d  %5.2f ms/step\n', ...
            i, 100*r.THD, r.sw.fsw, r.nRelax, r.msStep);
end
end

function [nSw, fsw] = switch_counts(runs)
% Switch changes and switching frequency of phases a, b, c, one row per run.
nSw = zeros(numel(runs), 3);
fsw = zeros(numel(runs), 3);
for i = 1:numel(runs)
    nSw(i, :) = runs(i).sw.nSw.';
    fsw(i, :) = runs(i).sw.fswPhase.';
end
end
