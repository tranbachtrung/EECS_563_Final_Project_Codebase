function ctrl = fcs_mpc(sys, X, ell, N, opts)
%FCS_MPC  Build a finite-control-set MPC (FCS-MPC) controller.
%
%   ctrl = FCS_MPC(sys, X, ell, N)
%   ctrl = FCS_MPC(sys, X, ell, N, opts)
%   [u, info] = ctrl.input(x)          % the mode to apply at state x
%
%   Each call to ctrl.input looks N steps ahead. It picks the mode sequence
%   that keeps the predicted states in X and has the lowest average stage
%   cost over the horizon:
%
%       minimize   1/(N+1) * sum over j = 0..N of ell(x(j))
%       subject to x(0) = x,  x(j+1) = A_u(j) x(j) + b_u(j),
%                  g_i(x(j)) >= 0  for j = 0..N and every i.
%
%   Only the first mode is returned. The equalities in X.q are left out,
%   because they are invariants of the dynamics and hold anyway. If no
%   sequence keeps the state in X, the state constraints are dropped for that
%   step and info.relaxed is set to true.
%
%   The data are rescaled with normalize_problem before anything is built.
%   This multiplies the objective by a positive constant, so it does not
%   change the chosen mode.
%
%   Inputs
%     sys   the system (sys.n, sys.m, sys.A{u}, sys.b{u}, optionally sys.scale)
%     X     the state constraints X.g = {g_i}, with g_i(x) >= 0, plus X.q and
%           X.sample. X should contain only what the MPC is to enforce. ell >= 0
%           does not belong in it: it adds nothing here, and Gurobi cannot
%           handle it because it is not convex. X is first checked with
%           check_region (samples in X, ell >= 0, controlled invariance), and
%           a region that fails is an error. Compactness is not checked,
%           since the MPC does not need it.
%     ell   the stage cost, written column-wise like every other handle
%     N     horizon length (the number of future modes chosen)
%     opts  (optional) struct with
%             backend    'gurobi' (default) or 'enumerate'
%               'gurobi'     solves a mixed-integer program with one binary
%                            per mode and step (see fcs_mpc_gurobi). It needs
%                            some coordinates whose update does not depend on
%                            the mode, such as the cosine and sine of an angle.
%               'enumerate'  tries all m^N mode sequences (see
%                            fcs_mpc_enumerate). It works for any switched
%                            affine system, but only while m^N stays small.
%             scale      state scaling for normalize_problem (default sys.scale)
%             mipGap     Gurobi's relative gap (default 1e-9)
%             mipGapAbs  Gurobi's absolute gap (default 1e-11)
%             threads    Gurobi threads (default 1, the best choice for parallel runs)
%             tol        constraint tolerance of 'enumerate' (default 1e-9)
%             checkRegion  run check_region on X first (default true)
%
%   Output   ctrl, a struct with
%     input      @(x) returning [u, info]. x is n-by-1 in original units, u is
%                a mode in 1..m, and info has
%                  J        the optimal objective, in the units of ell
%                  relaxed  true if the state constraints had to be dropped
%                  time     the time the call took, in seconds
%     N, backend, scaleInfo
%
%   Under parfor, build the controller inside the loop body. The compiled
%   YALMIP optimizer objects do not transfer reliably to the workers.
%
%   Example (x+ = 0.5*x +/- 0.5 on X = [-1, 1] with ell = x^2)
%       sys = struct('n', 1, 'm', 2, 'A', {{0.5, 0.5}}, 'b', {{0.5, -0.5}});
%       ell = @(x) x(1,:).^2;
%       X   = struct('g', {{@(x) 1 - x(1,:).^2}}, 'q', {{}}, ...
%                    'sample', @(Ns) 2*rand(1, Ns) - 1);
%       ctrl = fcs_mpc(sys, X, ell, 3, struct('backend', 'enumerate'));
%       [u, info] = ctrl.input(0.5)      % u = 2, which moves x toward 0
%
%   See also fcs_mpc_gurobi, fcs_mpc_enumerate, simulate_closed_loop.

if nargin < 5 || isempty(opts), opts = struct(); end
def = struct('backend', 'gurobi', 'scale', [], 'mipGap', 1e-9, 'mipGapAbs', 1e-11, 'threads', 1, ...
             'tol', 1e-9, 'checkRegion', true);
f = fieldnames(def);
for k = 1:numel(f)
    if ~isfield(opts, f{k}) || isempty(opts.(f{k})), opts.(f{k}) = def.(f{k}); end
end
if ~(isscalar(N) && N >= 1 && N == round(N))
    error('fcs_mpc:horizon', 'N must be a positive integer.');
end

% The FCS-MPC region normally leaves ell out of X.g, so that warning is noise here.
% The warning states are restored afterwards.
warnState = [warning('off', 'check_problem:ellNotInG'), warning('off', 'check_region:warning')];
restoreWarn = onCleanup(@() warning(warnState));
check_problem(sys, X, ell);
if opts.checkRegion
    check_region(sys, X, ell, struct('archimedean', false, 'verbose', false));
end
clear restoreWarn

[sysS, XS, ellS, sc] = normalize_problem(sys, X, ell, opts.scale);

switch lower(opts.backend)
    case 'gurobi',    solveS = fcs_mpc_gurobi(sysS, XS, ellS, N, opts);
    case 'enumerate', solveS = fcs_mpc_enumerate(sysS, XS, ellS, N, opts);
    otherwise, error('fcs_mpc:backend', 'opts.backend must be ''gurobi'' or ''enumerate''.');
end

ctrl.N         = N;
ctrl.backend   = lower(opts.backend);
ctrl.scaleInfo = sc;
ctrl.input     = @(x) mpc_input(x, solveS, sc);
end

% =========================================================================
function [u, info] = mpc_input(x, solveS, sc)
% Scale the state, solve, and put the cost back into original units.
t = tic;
[u, Js, relaxed] = solveS(x(:) ./ sc.s);
info.J       = Js/sc.kappa;
info.relaxed = relaxed;
info.time    = toc(t);
end
