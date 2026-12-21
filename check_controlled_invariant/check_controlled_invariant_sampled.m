function res = check_controlled_invariant_sampled(sys, X, Ns, opts)
%CHECK_CONTROLLED_INVARIANT_SAMPLED  Test controlled invariance of X on sampled states.
%
%   res = CHECK_CONTROLLED_INVARIANT_SAMPLED(sys, X, Ns)
%   res = CHECK_CONTROLLED_INVARIANT_SAMPLED(sys, X, Ns, opts)
%
%   X is controlled invariant if from every point of X at least one mode
%   keeps the next state in X. This function draws Ns points from X and
%   checks, for each one, whether some mode u gives g_i(A_u x + b_u) >= -tol
%   for every i and |q_j(A_u x + b_u)| <= tol for every j. A point where no
%   mode does is a counterexample. Finding no counterexample is evidence, not
%   a proof.
%
%   Inputs
%     sys   sys.n, sys.m, sys.A{u}, sys.b{u}
%     X     X.g, X.q (column-wise handles) and X.sample, which must return
%           n-by-Ns points of X
%     Ns    the number of points to test
%     opts  (optional) opts.seed (default 3) and opts.tol (default 1e-9). The
%           global random number generator is restored afterwards.
%
%   Output   res, a struct with
%     nSamples, nViolations   how many points were tested, and how many failed
%     violating               the indices of the failing points
%     margin                  for each point, the largest over the modes of
%                             min_i g_i(next state); positive means strictly inside
%     worstMargin             the smallest margin
%     ok                      true if no point failed
%
%   Example (x+ = 0.5*x +/- 0.5 on X = [-1, 1] with ell = x^2)
%       sys = struct('n', 1, 'm', 2, 'A', {{0.5, 0.5}}, 'b', {{0.5, -0.5}});
%       ell = @(x) x(1,:).^2;
%       X   = struct('g', {{ell, @(x) 1 - x(1,:).^2}}, 'q', {{}}, ...
%                    'sample', @(Ns) 2*rand(1, Ns) - 1);
%       r = check_controlled_invariant_sampled(sys, X, 1000);
%       fprintf('%d of %d samples violate\n', r.nViolations, r.nSamples);

if nargin < 4 || isempty(opts), opts = struct(); end
seed = getf(opts, 'seed', 3);
tol  = getf(opts, 'tol', 1e-9);
if ~isfield(X, 'sample') || isempty(X.sample)
    error('check_controlled_invariant_sampled:sample', 'X.sample is required.');
end
g = getf(X, 'g', {});
q = getf(X, 'q', {});

st = rng;  rng(seed);
P  = X.sample(Ns);
rng(st);

margin = -inf(1, Ns);
for u = 1:sys.m
    Y  = sys.A{u}*P + sys.b{u};
    mg = inf(1, Ns);
    for i = 1:numel(g), mg = min(mg, g{i}(Y)); end
    okq = true(1, Ns);
    for j = 1:numel(q), okq = okq & abs(q{j}(Y)) <= tol; end
    mg(~okq) = -inf;                    % a mode that breaks an equality does not count
    margin   = max(margin, mg);
end
res.nSamples    = Ns;
res.violating   = find(margin < -tol);
res.nViolations = numel(res.violating);
res.margin      = margin;
res.worstMargin = min(margin);
res.ok          = (res.nViolations == 0);
end

function v = getf(s, f, v)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); end
end
