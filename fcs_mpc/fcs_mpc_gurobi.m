function solve = fcs_mpc_gurobi(sys, X, ell, N, opts)
%FCS_MPC_GUROBI  Solve the FCS-MPC problem as a mixed-integer program with Gurobi.
%
%   solve = FCS_MPC_GUROBI(sys, X, ell, N)
%   solve = FCS_MPC_GUROBI(sys, X, ell, N, opts)
%   [u, J, relaxed] = solve(x)
%
%   Every step j of the horizon gets one binary delta(u,j) per mode, and
%   exactly one of them is 1. Written directly, the next state would be
%   (sum of delta times A_u) times x, a product of binary and continuous
%   variables. To keep the problem linear in the binaries, the state is split
%   in two parts:
%
%     z  coordinates whose update is the same for every mode and involves
%        only z, for example the cosine and sine of an angle that advances by
%        a fixed step. They are found automatically.
%     y  all other coordinates. Their update must use the same matrix A_yy
%        in every mode: y+ = A_yy*y + A_yz,u*z + b_y,u.
%
%   Since z does not depend on the decisions, it is predicted over the whole
%   horizon before each solve and passed in as data. The mode then enters
%   only through the known vectors c(u,j) = A_yz,u*z(j) + b_y,u, and
%
%       y(j+1) = A_yy*y(j) + sum over u of c(u,j)*delta(u,j)
%
%   is linear in the binaries. The objective is 1/(N+1) * sum of ell(x(j))
%   for j = 0..N, with g_i(x(j)) >= 0 at every step.
%
%   The model is compiled once with YALMIP's optimizer, so each call only
%   loads new numbers. If there are no z coordinates, or A_yy changes with the
%   mode, the error message points to the 'enumerate' backend. If the horizon
%   is infeasible, a second compiled model without the state constraints is
%   solved and relaxed is set to true. Gurobi runs with tight gaps
%   (MIPGap = 1e-9, MIPGapAbs = 1e-11), because the minimizer itself is
%   applied, not only its value. It also runs on a single thread by default.
%   These problems are small, so extra threads barely speed up one solve, and
%   when several closed loops run in parallel (parfor), multi-threaded solves
%   compete for the cores and everything slows down.
%
%   It is normally called through fcs_mpc, which rescales the problem first.
%   Called directly, it works in the units it is given.
%
%   Inputs
%     sys   sys.n, sys.m, sys.A{u}, sys.b{u}
%     X     X.g = {g_i}, the state constraints g_i(x) >= 0 (X.q is ignored).
%           If ell and the g_i are convex quadratics, Gurobi sees a MIQCP.
%     ell   the stage cost (must work on a YALMIP sdpvar)
%     N     horizon length
%     opts  (optional) opts.mipGap (default 1e-9), opts.mipGapAbs (default 1e-11),
%           opts.threads (number of Gurobi threads, default 1)
%
%   Output
%     solve   @(x) returning [u, J, relaxed]: the mode to apply, the optimal
%             objective, and whether the state constraints had to be dropped
%
%   Example (y+ = 0.5*y +/- 0.5*z, where the second state z = 1 is the same in both modes)
%       sys = struct('n', 2, 'm', 2, 'A', {{[0.5 0.5; 0 1], [0.5 -0.5; 0 1]}}, ...
%                    'b', {{[0; 0], [0; 0]}});
%       X   = struct('g', {{@(x) 1 - x(1,:).^2}});
%       ell = @(x) x(1,:).^2;
%       solve = fcs_mpc_gurobi(sys, X, ell, 3);
%       [u, J] = solve([0.5; 1])         % u = 2, J = 0.1377
%
%   See also fcs_mpc, fcs_mpc_enumerate.

if nargin < 5 || isempty(opts), opts = struct(); end
gap     = getf(opts, 'mipGap', 1e-9);
gapAbs  = getf(opts, 'mipGapAbs', 1e-11);
threads = getf(opts, 'threads', 1);
relTol  = 1e-12;            % relative tolerance when comparing A_u and b_u across modes

n = sys.n;  m = sys.m;
[iZ, iY] = mode_independent_coordinates(sys, relTol);
if ~any(iZ)
    error('fcs_mpc_gurobi:noIndependent', ['No coordinates evolve independently of the ' ...
          'mode, so the dynamics are not linear in the binaries. Use opts.backend = ''enumerate''.']);
end
Ayy = sys.A{1}(iY, iY);
for u = 2:m
    if norm(sys.A{u}(iY, iY) - Ayy, inf) > relTol*max(1, norm(Ayy, inf))
        error('fcs_mpc_gurobi:modeDependentA', ['A_u restricted to the mode-dependent ' ...
              'coordinates differs between modes. Use opts.backend = ''enumerate''.']);
    end
end
Azz = sys.A{1}(iZ, iZ);   bz = sys.b{1}(iZ);
Ayz = cellfun(@(A) A(iY, iZ), sys.A, 'UniformOutput', false);
by  = cellfun(@(b) b(iY),     sys.b, 'UniformOutput', false);
ny  = nnz(iY);  nz = nnz(iZ);
Ey  = zeros(n, ny);  Ey(iY, :) = eye(ny);     % put y and z back together: x = Ey*y + Ez*z
Ez  = zeros(n, nz);  Ez(iZ, :) = eye(nz);

% The model. y0, Zp and Cp are parameters, which take new values at each call.
y     = sdpvar(ny, N + 1, 'full');
delta = binvar(m, N, 'full');
y0    = sdpvar(ny, 1);                  % y at the current time
Zp    = sdpvar(nz, N + 1, 'full');      % z predicted over the horizon
Cp    = sdpvar(ny, m*N, 'full');        % c(u,j), stored in column (j-1)*m + u

dyn = [y(:, 1) == y0, sum(delta, 1) == 1];
for j = 1:N
    dyn = [dyn, y(:, j+1) == Ayy*y(:, j) + Cp(:, (j-1)*m + (1:m))*delta(:, j)]; %#ok<AGROW>
end
g = getf(X, 'g', {});
obj = 0;  stateCon = [];
for j = 1:N + 1
    xj  = Ey*y(:, j) + Ez*Zp(:, j);
    obj = obj + ell(xj);
    for i = 1:numel(g), stateCon = [stateCon, g{i}(xj) >= 0]; end %#ok<AGROW>
end
obj = obj/(N + 1);

% z is passed in only if the cost or a constraint uses it; otherwise YALMIP
% would be given a parameter that appears nowhere in the model.
used = ismember(getvariables(Zp), unique([depends(obj), depends([dyn, stateCon])]));
if any(used), params = {y0, Zp, Cp}; else, params = {y0, Cp}; end

ops  = sdpsettings('solver', 'gurobi', 'verbose', 0, 'cachesolvers', 1, ...
                   'gurobi.MIPGap', gap, 'gurobi.MIPGapAbs', gapAbs, 'gurobi.Threads', threads);
optS = optimizer([dyn, stateCon], obj, ops, params, {delta(:, 1), obj});
optR = optimizer(dyn,             obj, ops, params, {delta(:, 1), obj});

data  = @(x) horizon_data(x, iY, iZ, Azz, bz, Ayz, by, N, m, any(used));
solve = @(x) gurobi_step(x, optS, optR, data);
end

% =========================================================================
function [u, J, relaxed] = gurobi_step(x, optS, optR, data)
d = data(x);
[sol, code] = optS(d);
relaxed = (code ~= 0);
if relaxed                                     % no feasible sequence, so solve
    [sol, code] = optR(d);                     % again without the state constraints
    if code ~= 0
        error('fcs_mpc_gurobi:solver', 'FCS-MPC failed: %s', yalmiperror(code));
    end
end
[~, u] = max(sol{1});
J = sol{2};
end

function d = horizon_data(x, iY, iZ, Azz, bz, Ayz, by, N, m, withZ)
% Predict z over the horizon, then work out c(u,j) for every mode and step.
x = x(:);
Z = zeros(numel(bz), N + 1);
Z(:, 1) = x(iZ);
for j = 1:N, Z(:, j+1) = Azz*Z(:, j) + bz; end
C = zeros(numel(by{1}), m*N);
for u = 1:m
    C(:, u:m:end) = Ayz{u}*Z(:, 1:N) + by{u};
end
if withZ, d = {x(iY), Z, C}; else, d = {x(iY), C}; end
end

function [iZ, iY] = mode_independent_coordinates(sys, relTol)
% Find the largest set of coordinates whose update is the same in every mode
% and only depends on coordinates from that same set.
A1 = sys.A{1};  b1 = sys.b{1};
tolA = relTol*max(1, norm(A1, inf));
iZ = true(sys.n, 1);
for u = 2:sys.m
    iZ = iZ & all(abs(sys.A{u} - A1) <= tolA, 2) & abs(sys.b{u} - b1) <= tolA;
end
changed = true;
while changed                                  % drop rows that depend on coordinates outside the set
    keep    = iZ & all(abs(A1(:, ~iZ)) <= tolA, 2);
    changed = ~isequal(keep, iZ);
    iZ      = keep;
end
iY = ~iZ;
end

function v = getf(s, f, v)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); end
end
