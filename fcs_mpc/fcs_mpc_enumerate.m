function solve = fcs_mpc_enumerate(sys, X, ell, N, opts)
%FCS_MPC_ENUMERATE  Solve the FCS-MPC problem by trying every mode sequence.
%
%   solve = FCS_MPC_ENUMERATE(sys, X, ell, N)
%   solve = FCS_MPC_ENUMERATE(sys, X, ell, N, opts)
%   [u, J, relaxed] = solve(x)
%
%   This is the brute-force solution. It predicts the state under all m^N
%   mode sequences at once (vectorized), discards those that leave X at any
%   step j = 0..N, and returns the first mode of the cheapest one left. It
%   solves the same problem as fcs_mpc_gurobi by an independent route, which
%   makes it a cross-check, and it works for any switched affine system. The
%   cost grows as m^N: 7^5 = 16807 sequences is quick, a few more steps of
%   horizon is not.
%
%   It is normally called through fcs_mpc, which rescales the problem first.
%   Called directly, it works in the units it is given.
%
%   Inputs
%     sys   sys.n, sys.m, sys.A{u}, sys.b{u}
%     X     X.g = {g_i}, the state constraints g_i(x) >= 0 (X.q is ignored)
%     ell   the stage cost. It and the g_i must accept an n-by-M array of
%           states and return one value per column.
%     N     horizon length
%     opts  (optional) opts.tol, how far below zero a g_i may go before the
%           sequence counts as leaving X (default 1e-9)
%
%   Output
%     solve   @(x) returning [u, J, relaxed]. u is the mode to apply,
%             J = 1/(N+1) * sum of ell over the best predicted trajectory, and
%             relaxed is true if no sequence stayed in X (the constraints are
%             then ignored for this step).
%
%   Example
%       sys.n = 1; sys.m = 2; sys.A = {0.9, 0.9}; sys.b = {1, -1};
%       X.g = {@(x) 4 - x(1,:).^2};  ell = @(x) x(1,:).^2;
%       solve = fcs_mpc_enumerate(sys, X, ell, 3);
%       [u, J] = solve(0.5)          % u = 2, which moves x toward 0
%
%   See also fcs_mpc, fcs_mpc_gurobi.

if nargin < 5 || isempty(opts), opts = struct(); end
tol = getf(opts, 'tol', 1e-9);
maxSequences = 5e6;         % the predicted states then take 40*n MB
m = sys.m;
if m^N > maxSequences
    error('fcs_mpc_enumerate:size', ...
          '%d^%d = %g sequences is too many to enumerate; use the ''gurobi'' backend.', m, N, m^N);
end

% List every sequence once. Row q+1 of seq is sequence number q written in
% base m, with the first step as the lowest digit. sel{u,j} marks the
% sequences that use mode u at step j.
q   = (0:m^N - 1).';
seq = zeros(m^N, N);
for j = 1:N, seq(:, j) = mod(floor(q/m^(j - 1)), m) + 1; end
sel = cell(m, N);
for j = 1:N
    for u = 1:m, sel{u, j} = (seq(:, j) == u); end
end
g = getf(X, 'g', {});

solve = @(x) enumerate_step(x, sys, g, ell, N, seq, sel, tol);
end

% =========================================================================
function [u, J, relaxed] = enumerate_step(x, sys, g, ell, N, seq, sel, tol)
M  = size(seq, 1);
Xc = repmat(x(:), 1, M);              % one column per sequence
Jc = ell(Xc);
ok = feasible(Xc, g, tol);
for j = 1:N
    Xn = zeros(size(Xc));
    for v = 1:sys.m
        s = sel{v, j};
        Xn(:, s) = sys.A{v}*Xc(:, s) + sys.b{v};
    end
    Xc = Xn;
    Jc = Jc + ell(Xc);
    ok = ok & feasible(Xc, g, tol);
end
relaxed = ~any(ok);
if ~relaxed, Jc(~ok) = inf; end
[Jm, i] = min(Jc);
u = seq(i, 1);
J = Jm/(N + 1);
end

function ok = feasible(Xc, g, tol)
ok = true(1, size(Xc, 2));
for i = 1:numel(g), ok = ok & (g{i}(Xc) >= -tol); end
end

function v = getf(s, f, v)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); end
end
