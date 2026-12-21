function ok = dev_checks_three_phase_rl()
%DEV_CHECKS_THREE_PHASE_RL  Development tests for the inverter example.
%
%   ok = DEV_CHECKS_THREE_PHASE_RL()
%
%   The dev folder holds development tests; no other code depends on it. The
%   checks take under a minute and need YALMIP, MOSEK and Gurobi. Each one
%   targets an error that would not crash anything but would give wrong
%   numbers:
%     1. the 4-state switched affine model matches the Euler model in
%        (xi, theta),
%     2. the analytic baseline gives nu = 4.77e-4 (eps_b = 0.2152, phi = 0.9711),
%     3. the Gurobi and enumeration backends of fcs_mpc agree on the optimal
%        cost and on the voltage they apply,
%     4. building h(A_u x + b_u) numerically ('matrix') and symbolically
%        ('yalmip') gives the same rho at d = 1 and 2, compose_matrix is
%        exact, and monolist uses the same monomial order as monpowers,
%     5. X is controlled invariant on random samples,
%     6. one_step_sdp_size gives the expected SDP sizes for d = 1..6,
%     7. normalize_problem gives the expected rescaled problem: cost x1^2 + x2^2,
%        disk 1 - x1^2 - x2^2, circle x3^2 + x4^2 - 1, kappa = ||iref||^2/Dxi^2,
%     8. check_region accepts the default disk, with R = sqrt(Dxi^2 + 1) = 1.640,
%        and an ellipse, and rejects a disk too small to be invariant, a
%        region that is not compact, and a sampler that leaves X.
%
%   Output   ok, true if every check passed. Each check prints one line.
%
%   Example (from the root folder of the code)
%       setup_paths;  addpath(fullfile(pwd, 'examples', 'three_phase_rl', 'dev'));
%       dev_checks_three_phase_rl

par = three_phase_rl_params();
[sys, ell, ex] = three_phase_rl_system(par);
[X, Xmpc, sys.scale] = three_phase_rl_region(par.region, ell);
Dxi = par.region.Dxi;
rs  = RandStream('mt19937ar', 'Seed', 3);
pass = true(1, 0);
fprintf('\n--- dev_checks_three_phase_rl ------------------------------------\n');

% Check 1: the 4-state model against the Euler model.
e = 0;
for t = 1:200
    xi = 0.5*Dxi*randn(rs, 2, 1);  th = 2*pi*rand(rs);  s = double(rand(rs, 3, 1) > 0.5);
    ref = ex.eulerStep(xi, th, s);                         % returns [xi+; theta+]
    xp  = sys.A{ex.modeOf(s)}*ex.toState(xi, th) + sys.b{ex.modeOf(s)};
    e   = max(e, norm(xp - ex.toState(ref(1:2), ref(3)), inf));
end
pass(end+1) = report('1 4-state model == Euler model in (xi, theta)', e, 1e-12);

% Check 2: the analytic baseline.
[nu, bi] = three_phase_rl_baseline(par);
okb = abs(nu - 4.77e-4) < 0.005e-4 && abs(bi.eps_b - 0.2152) < 5e-5 && abs(bi.phi - 0.9711) < 5e-5;
fprintf('  2 baseline nu = %.4e, sqrt = %.3f %%, eps_b = %.4f, phi = %.4f  [%s]\n', ...
        nu, 100*sqrt(nu), bi.eps_b, bi.phi, okstr(okb));
pass(end+1) = okb;

% Check 3: the two MPC backends, along a trajectory and at random states.
cg = fcs_mpc(sys, Xmpc, ell, par.N, struct('backend', 'gurobi'));
ce = fcs_mpc(sys, Xmpc, ell, par.N, struct('backend', 'enumerate'));
x  = ex.toState(0.4*[1; 1], 0.7);
dJ = 0;  dv = 0;  tg = 0;  te = 0;  nrel = 0;
P  = X.sample(50);                                        % and 50 random states of X
for k = 1:150
    if k <= 100, xk = x; else, xk = P(:, k - 100); end
    [ug, ig] = cg.input(xk);
    [ue, ie] = ce.input(xk);
    [~, th]  = ex.fromState(xk);
    G  = ex.gamma(th);
    dJ = max(dJ, abs(ig.J - ie.J)/max(abs(ie.J), 1e-12));
    dv = max(dv, norm(G*sys.modeInfo.sw(ug, :).' - G*sys.modeInfo.sw(ue, :).', inf));
    tg = tg + ig.time;  te = te + ie.time;  nrel = nrel + ig.relaxed + ie.relaxed;
    if k <= 100, x = sys.A{ug}*x + sys.b{ug}; end
end
pass(end+1) = report('3 MPC value: Gurobi == enumerate (relative)', dJ, 1e-6);
pass(end+1) = report('3 MPC applied voltage: Gurobi == enumerate', dv, 1e-9);
fprintf('    %.2f ms/step Gurobi, %.2f ms/step enumerate, %d relaxed\n', ...
        1e3*tg/150, 1e3*te/150, nrel);

% Check 4: composing h with f_u.
xs = sdpvar(4, 1);  xr = randn(rs, 4, 1);
for deg = [2 4]                                          % the degree 2d of h
    Pm = monpowers(4, deg);
    vm = monolist(xs, deg);
    assign(xs, xr);
    e1 = norm(value(vm) - prod(xr.'.^Pm, 2), inf);        % same order as monpowers?
    T  = compose_matrix(Pm, sys.A{5}, sys.b{5});
    y  = sys.A{5}*xr + sys.b{5};
    e2 = norm(T*prod(xr.'.^Pm, 2) - prod(y.'.^Pm, 2), inf)/norm(prod(y.'.^Pm, 2), inf);
    pass(end+1) = report(sprintf('4 monolist order == monpowers (2d = %d)', deg), e1, 1e-12); %#ok<AGROW>
    pass(end+1) = report(sprintf('4 T_u v(x) == v(A_u x + b_u) (2d = %d, rel)', deg), e2, 1e-12); %#ok<AGROW>
end
for d = 1:2
    om = sos_one_step_lower_bound(sys, X, ell, d, struct('composition', 'matrix'));
    oy = sos_one_step_lower_bound(sys, X, ell, d, struct('composition', 'yalmip'));
    pass(end+1) = report(sprintf('4 rho^(%d): matrix == yalmip (rel; %.4e)', d, om.rho), ...
                         abs(om.rho - oy.rho)/om.rho, 1e-6); %#ok<AGROW>
    fprintf('    minres %.2e / %.2e, sosresRel %.2e / %.2e\n', om.minres, oy.minres, ...
            om.sosresRel, oy.sosresRel);
end

% Check 5: controlled invariance on samples.
ci = check_controlled_invariant_sampled(sys, Xmpc, 4000);
fprintf('  5 X controlled invariant on %d samples: %d violations, worst margin %.3e  [%s]\n', ...
        ci.nSamples, ci.nViolations, ci.worstMargin, okstr(ci.ok));
pass(end+1) = ci.ok;

% Check 6: the SDP sizes. The rows of tab are variables, equalities and the
% size of the largest LMI, for d = 1..6.
S   = one_step_sdp_size(sys, X, ell, 1:6);
tab = [162 1540 8960 38470 133518 394947; 105 490 1470 3465 7007 12740; 5 15 35 70 126 210];
got = [[S.nVar]; [S.nEq]; [S.largestLMI]];
ok6 = isequal(got, tab) && all([S.nLMI] == 35);
fprintf('  6 SDP size: variables %s\n              equalities %s\n              largest LMI %s, %d LMIs  [%s]\n', ...
        mat2str(got(1, :)), mat2str(got(2, :)), mat2str(got(3, :)), S(1).nLMI, okstr(ok6));
pass(end+1) = ok6;

% Check 7: the rescaling.
[sysS, XS, ellS, sc] = normalize_problem(sys, X, ell);
Sd  = diag([Dxi Dxi 1 1]);  Si = diag(1./diag(Sd));
eA  = 0;
for u = 1:sys.m
    eta  = sys.modeInfo.sw(u, 1) - 0.5*sum(sys.modeInfo.sw(u, 2:3));
    iota = sqrt(3)/2*(sys.modeInfo.sw(u, 3) - sys.modeInfo.sw(u, 2));
    Cu   = (2/3)*[iota eta; eta -iota];
    A1   = Si*[par.Ad, par.kv*Cu; zeros(2), par.M]*Sd;     % scaled by hand, for comparison
    eA   = max([eA, norm(sysS.A{u} - A1, inf), norm(sysS.b{u} - Si*[par.bxi; 0; 0], inf)]);
end
cf  = @(p) full(getbase(p(xs)));                % constant term, then the coefficients
ec  = max([norm(cf(ellS) - [0 1 1], inf), norm(cf(XS.g{1}) - [0 1 1], inf), ...
           norm(cf(XS.g{2}) - [1 -1 -1], inf), norm(cf(XS.q{1}) - [-1 1 1], inf)]);
ek  = abs(sc.kappa - par.normI2/Dxi^2)/sc.kappa;
pass(end+1) = report('7 normalize: A_u, b_u == hand-scaled model', eA, 0);
pass(end+1) = report('7 normalize: ell, g, q coefficients as expected', ec, 0);
pass(end+1) = report('7 normalize: kappa == ||iref||^2/Dxi^2 (rel)', ek, 4*eps);

% Check 8: the region check accepts good regions and rejects bad ones.
quiet = struct('verbose', false, 'fatal', false);
rc = check_region(sys, X, ell, quiet);
pass(end+1) = report(sprintf('8 default disk accepted, R = %.4f (expected 1.640)', rc.R), ...
                     double(~rc.ok) + abs(rc.R - sqrt(Dxi^2 + 1)), 1e-4);
[Xe, ~, se] = three_phase_rl_region(struct('type', 'ellipse', 'P', diag([1/1.3^2, 1])), ell);
sysE = sys;  sysE.scale = se;
rc = check_region(sysE, Xe, ell, quiet);
fprintf('  8 ellipse (1.3 x 1.0) accepted: %s  [%s]\n', mat2str(rc.ok), okstr(rc.ok));
pass(end+1) = rc.ok;
[Xs, ~, ss] = three_phase_rl_region(struct('type', 'disk', 'Dxi', 0.05), ell);
sysT = sys;  sysT.scale = ss;
rc = check_region(sysT, Xs, ell, quiet);
okT = ~rc.ok && ~rc.invariance.ok;
fprintf('  8 tiny disk (0.05) rejected as not invariant (%d of %d samples)  [%s]\n', ...
        rc.invariance.nViolations, rc.invariance.nSamples, okstr(okT));
pass(end+1) = okT;
Xu = X;  Xu.g = {ell};                           % no bound on xi: not compact
rc = check_region(sys, Xu, ell, quiet);
okU = ~rc.ok && ~rc.archimedean;
fprintf('  8 region without the disk rejected as not compact  [%s]\n', okstr(okU));
pass(end+1) = okU;
Xb = X;  Xb.sample = @(Ns) 2*X.sample(Ns);       % a sampler that leaves X
rc = check_region(sys, Xb, ell, quiet);
okB = ~rc.ok && ~rc.samplesInX;
fprintf('  8 sampler returning points outside X rejected  [%s]\n', okstr(okB));
pass(end+1) = okB;

ok = all(pass);
fprintf('--- %d/%d checks passed ------------------------------------------\n\n', nnz(pass), numel(pass));
if ~ok, warning('dev_checks:fail', 'Some checks FAILED.'); end
end

% =========================================================================
function p = report(name, err, tol)
p = (err <= tol);
fprintf('  %-50s max err = %.2e  [%s]\n', name, err, okstr(p));
end

function s = okstr(p)
if p, s = 'ok'; else, s = 'FAIL'; end
end
