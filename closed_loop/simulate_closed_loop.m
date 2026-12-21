function res = simulate_closed_loop(sys, ell, ctrl, x0, Nsim, opts)
%SIMULATE_CLOSED_LOOP  Run a controller in closed loop and record its average cost.
%
%   res = SIMULATE_CLOSED_LOOP(sys, ell, ctrl, x0, Nsim)
%   res = SIMULATE_CLOSED_LOOP(sys, ell, ctrl, x0, Nsim, opts)
%
%   From x0, the controller picks a mode at every step, the state moves by
%   x_{k+1} = A_u x_k + b_u, and the stage cost ell(x_k) is recorded. The
%   average of these costs is what the controller achieves from x0, and so an
%   upper bound on the best achievable average cost.
%
%   Inputs
%     sys    the system (sys.A{u}, sys.b{u} for u = 1..sys.m)
%     ell    the stage cost, written column-wise
%     ctrl   a controller struct. ctrl.input(x) must return [u, info], with u
%            a mode in 1..m. If info has the fields J and relaxed (as from
%            fcs_mpc and switching_law), they are recorded too.
%     x0     the initial state, n-by-1
%     Nsim   the number of steps
%     opts   (optional) struct with
%              verbose     0 for no output (default), 1 for a progress line every
%                          printEvery steps
%              printEvery  steps between progress lines (default 2000)
%              tag         text at the start of each progress line (default '')
%
%   Output   res, a struct with
%     x        the states x_0..x_Nsim, n-by-(Nsim+1)
%     u        the modes applied, 1-by-Nsim
%     ell      the stage costs ell(x_0)..ell(x_{Nsim-1})
%     Jrun     the running average: Jrun(k) is the mean of the first k costs
%     Jbar     Jrun(end), the estimate of the long-run average cost
%     Jpred    the controller's predicted objective at each step (NaN if not given)
%     relaxed  true at the steps where the controller dropped its constraints
%     nRelax   the number of such steps
%     time     total wall time in seconds, and msStep, the average per step in ms
%
%   Example (FCS-MPC on x+ = 0.5*x +/- 0.5 on X = [-1, 1] with ell = x^2; here rho* = 1/9)
%       sys = struct('n', 1, 'm', 2, 'A', {{0.5, 0.5}}, 'b', {{0.5, -0.5}});
%       ell = @(x) x(1,:).^2;
%       X   = struct('g', {{@(x) 1 - x(1,:).^2}}, 'q', {{}}, ...
%                    'sample', @(Ns) 2*rand(1, Ns) - 1);
%       ctrl = fcs_mpc(sys, X, ell, 3, struct('backend', 'enumerate'));
%       res  = simulate_closed_loop(sys, ell, ctrl, 0.9, 200);
%       res.Jbar                         % 0.1145

if nargin < 6 || isempty(opts), opts = struct(); end
verbose    = getf(opts, 'verbose', 0);
printEvery = getf(opts, 'printEvery', 2000);
tag        = getf(opts, 'tag', '');

n       = numel(x0);
x       = zeros(n, Nsim + 1);   x(:, 1) = x0(:);
u       = zeros(1, Nsim);
cost    = zeros(1, Nsim);
Jpred   = nan(1, Nsim);
relaxed = false(1, Nsim);
tRun = tic;
for k = 1:Nsim
    [uk, info] = ctrl.input(x(:, k));
    u(k) = uk;
    if isfield(info, 'J'),       Jpred(k)   = info.J;       end
    if isfield(info, 'relaxed'), relaxed(k) = info.relaxed; end
    cost(k)   = ell(x(:, k));
    x(:, k+1) = sys.A{uk}*x(:, k) + sys.b{uk};
    if verbose >= 1 && (mod(k, printEvery) == 0 || k == Nsim)
        elapsed = toc(tRun);
        fprintf('%s k = %6d/%d  running avg = %.6e  %5.2f ms/step  eta %4.0f s\n', ...
                tag, k, Nsim, mean(cost(1:k)), 1e3*elapsed/k, elapsed*(Nsim - k)/k);
    end
end
res.x       = x;
res.u       = u;
res.ell     = cost;
res.Jrun    = cumsum(cost)./(1:Nsim);
res.Jbar    = res.Jrun(end);
res.Jpred   = Jpred;
res.relaxed = relaxed;
res.nRelax  = nnz(relaxed);
res.time    = toc(tRun);
res.msStep  = 1e3*res.time/Nsim;
end

function v = getf(s, f, v)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); end
end
