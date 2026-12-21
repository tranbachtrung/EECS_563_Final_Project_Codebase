function ctrl = switching_law(sys, X, V, opts)
%SWITCHING_LAW  The switching law u = argmin V(f_u(x)) over the admissible modes.
%
%   ctrl = SWITCHING_LAW(sys, X, V)
%   ctrl = SWITCHING_LAW(sys, X, V, opts)
%   [u, info] = ctrl.input(x)          % the mode to apply at state x
%
%   At every state x, the law looks one step ahead and picks the admissible
%   mode whose next state has the smallest value of V:
%
%       u(x) = argmin  V(A_u x + b_u)
%              subject to  A_u x + b_u in X,  u in {1, ..., m}.
%
%   V can be any function that can be evaluated on a batch of states, such as
%   a Lyapunov function, a value function, or the certificate h of
%   sos_one_step_lower_bound (out.h). The law needs no optimization solver: it
%   evaluates V at the m possible next states and keeps the best admissible
%   one. If no mode keeps the state in X, it takes the best mode overall and
%   sets info.relaxed = true.
%
%   Inputs
%     sys   the system (sys.n, sys.m, sys.A{u}, sys.b{u})
%     X     the region. A mode is admissible when g_i(f_u(x)) >= -tol for every
%           X.g{i} and |q_j(f_u(x))| <= tolEq for every X.q{j}. X is first
%           checked with check_region (samples in X, controlled invariance),
%           so it needs X.sample unless opts.checkRegion is false.
%     V     @(Y) returning a 1-by-N row of values for an n-by-N array Y of
%           states, written column-wise like the other handles
%     opts  (optional) struct with
%             tol          tolerance on g_i (default 1e-9)
%             tolEq        tolerance on q_j (default 1e-6)
%             ell          a stage cost, only used to check ell >= 0 in
%                          check_region (default: that check is skipped)
%             checkRegion  run check_region on X first (default true)
%
%   Output   ctrl, a struct with
%     input  @(x) returning [u, info]. x is n-by-1, u is a mode in 1..m, and
%            info has
%              J        V(f_u(x)), the value the law minimized
%              relaxed  true if no mode kept the state in X
%              time     the time the call took, in seconds
%     V      the function that was passed in
%
%   Example (V = h^(2) on x+ = 0.5*x +/- 0.5 on X = [-1, 1] with ell = x^2)
%       sys = struct('n', 1, 'm', 2, 'A', {{0.5, 0.5}}, 'b', {{0.5, -0.5}});
%       ell = @(x) x(1,:).^2;
%       X   = struct('g', {{ell, @(x) 1 - x(1,:).^2}}, 'q', {{}}, ...
%                    'sample', @(Ns) 2*rand(1, Ns) - 1);
%       out  = sos_one_step_lower_bound(sys, X, ell, 2);
%       ctrl = switching_law(sys, X, out.h, struct('ell', ell));
%       res  = simulate_closed_loop(sys, ell, ctrl, 0.9, 200);
%       fprintf('average cost %.4f, lower bound %.4f\n', res.Jbar, out.rho);
%
%   See also fcs_mpc, simulate_closed_loop, check_region.

if nargin < 4 || isempty(opts), opts = struct(); end
tol   = getf(opts, 'tol', 1e-9);
tolEq = getf(opts, 'tolEq', 1e-6);
g = getf(X, 'g', {});
q = getf(X, 'q', {});

if getf(opts, 'checkRegion', true)
    ell = getf(opts, 'ell', []);
    if isempty(ell), ell = @(x) zeros(1, size(x, 2)); end
    warnState = warning('off', 'check_region:warning');
    restoreWarn = onCleanup(@() warning(warnState));
    check_region(sys, X, ell, struct('archimedean', false, 'verbose', false));
end

% Stack the m affine maps, so that one product gives all next states.
n = sys.n;  m = sys.m;
Aall = cell2mat(sys.A(:));           % (m*n) x n
ball = cell2mat(sys.b(:));           % (m*n) x 1

ctrl.input = @(x) step(x);
ctrl.V     = V;

    function [u, info] = step(x)
        t0 = tic;
        Y  = reshape(Aall*x + ball, n, m);       % column u is f_u(x)
        ok = true(1, m);
        for i = 1:numel(g), ok = ok & (g{i}(Y) >= -tol);       end
        for j = 1:numel(q), ok = ok & (abs(q{j}(Y)) <= tolEq); end
        v = V(Y);
        relaxed = ~any(ok);
        if ~relaxed, v(~ok) = Inf; end
        [J, u] = min(v);
        info = struct('J', J, 'relaxed', relaxed, 'time', toc(t0));
    end
end

% =========================================================================
function v = getf(s, f, v)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); end
end
