function info = check_problem(sys, X, ell, d)
%CHECK_PROBLEM  Check that the problem data are well formed.
%
%   info = CHECK_PROBLEM(sys, X, ell)
%   info = CHECK_PROBLEM(sys, X, ell, d)
%
%   This catches malformed input before it turns into an obscure YALMIP error
%   halfway through building an SDP. The problem itself is never modified. An
%   error is raised when
%     - sys.n or sys.m is not a positive integer, sys.A{u} is not a real
%       n-by-n matrix, sys.b{u} is not a real n-by-1 vector, or sys.scale is
%       not a positive n-by-1 vector,
%     - ell, or an entry of X.g or X.q, is not a function handle,
%     - a handle is not a column-wise polynomial: it must work on an n-by-1
%       sdpvar and return one value per column of an n-by-N array,
%           ell = @(x) x(1,:).^2 + x(2,:).^2        % column-wise
%           ell = @(x) x(1)^2 + x(2)^2              % uses only the first column
%     - X.sample(Ns) does not return an n-by-Ns array,
%     - d is too small. Since h has degree 2d, 2d must be at least the largest
%       degree among ell, g_i and q_j.
%   If ell is not one of the X.g, there is only a warning. The SDP is then not
%   guaranteed to be feasible, but any bound it returns is still valid.
%
%   Compactness, ell >= 0 on X and controlled invariance take more work and
%   are left to check_region.
%
%   Inputs
%     sys, X, ell   the problem, as in sos_one_step_lower_bound
%     d             (optional) one or more relaxation orders
%
%   Output   info, a struct with
%     degEll   degree of ell
%     degG     degrees of the g_i
%     degQ     degrees of the q_j
%     dmin     the smallest admissible order d
%     ellInG   the index i of the X.g{i} that equals ell (0 if none does)
%
%   Example (x+ = 0.5*x +/- 0.5 on X = [-1, 1] with ell = x^2)
%       sys = struct('n', 1, 'm', 2, 'A', {{0.5, 0.5}}, 'b', {{0.5, -0.5}});
%       ell = @(x) x(1,:).^2;
%       X   = struct('g', {{ell, @(x) 1 - x(1,:).^2}}, 'q', {{}}, ...
%                    'sample', @(Ns) 2*rand(1, Ns) - 1);
%       info = check_problem(sys, X, ell, 1)
%
%   See also check_region.

% The system.
need(isfield(sys, 'n') && isscalar(sys.n) && sys.n >= 1 && sys.n == round(sys.n), ...
     'sys.n must be a positive integer.');
need(isfield(sys, 'm') && isscalar(sys.m) && sys.m >= 1 && sys.m == round(sys.m), ...
     'sys.m must be a positive integer.');
n = sys.n;  m = sys.m;
need(isfield(sys, 'A') && iscell(sys.A) && numel(sys.A) == m, 'sys.A must be a cell array with sys.m entries.');
need(isfield(sys, 'b') && iscell(sys.b) && numel(sys.b) == m, 'sys.b must be a cell array with sys.m entries.');
for u = 1:m
    need(isnumeric(sys.A{u}) && isequal(size(sys.A{u}), [n n]) && all(isfinite(sys.A{u}(:))) && isreal(sys.A{u}), ...
         sprintf('sys.A{%d} must be a real, finite %d x %d matrix.', u, n, n));
    need(isnumeric(sys.b{u}) && isequal(size(sys.b{u}), [n 1]) && all(isfinite(sys.b{u})) && isreal(sys.b{u}), ...
         sprintf('sys.b{%d} must be a real, finite %d x 1 vector.', u, n));
end
if isfield(sys, 'scale') && ~isempty(sys.scale)
    need(numel(sys.scale) == n && all(sys.scale(:) > 0), sprintf('sys.scale must be a positive %d x 1 vector.', n));
end

% The polynomials.
g = getf(X, 'g', {});
q = getf(X, 'q', {});
need(iscell(g) && iscell(q), 'X.g and X.q must be cell arrays of function handles.');

x  = sdpvar(n, 1);
rs = RandStream('mt19937ar', 'Seed', 0);   % own random stream, so the global one is left alone
Xr = randn(rs, n, 3);                      % a few points to test the handles on
info.degEll = check_handle(ell, 'ell', x, Xr);
info.degG   = zeros(1, numel(g));
info.degQ   = zeros(1, numel(q));
for i = 1:numel(g), info.degG(i) = check_handle(g{i}, sprintf('X.g{%d}', i), x, Xr); end
for j = 1:numel(q), info.degQ(j) = check_handle(q{j}, sprintf('X.q{%d}', j), x, Xr); end
info.dmin = max(1, ceil(max([info.degEll, info.degG, info.degQ])/2));

if isfield(X, 'sample') && ~isempty(X.sample)
    P = X.sample(5);
    need(isnumeric(P) && size(P, 1) == n && size(P, 2) == 5, ...
         sprintf('X.sample(Ns) must return a %d x Ns matrix.', n));
end

% The order d.
if nargin >= 4 && ~isempty(d)
    need(all(d >= 1 & d == round(d)), 'd must be a positive integer.');
    need(all(d >= info.dmin), sprintf(['d = %d is not admissible: need 2d >= max degree ' ...
         'of ell, g_i, q_j, i.e. d >= %d.'], min(d), info.dmin));
end

% Is ell one of the g_i? Compare values at random points.
info.ellInG = 0;
Xt = randn(rs, n, 50);
lv = ell(Xt);
for i = 1:numel(g)
    if max(abs(g{i}(Xt) - lv)) <= 1e-12*max(1, max(abs(lv)))
        info.ellInG = i;  break
    end
end
if info.ellInG == 0
    warning('check_problem:ellNotInG', ['ell is not one of X.g. The compact-region assumption ' ...
            'lists ell >= 0 as g_1; without it the SDP is not guaranteed feasible for every d.']);
end
end

% =========================================================================
function deg = check_handle(p, name, x, Xr)
% Check that p works on an sdpvar and column-wise on an array, and return
% its degree.
need(isa(p, 'function_handle'), sprintf('%s must be a function handle.', name));
try
    e = p(x);
catch err
    error('check_problem:handle', '%s fails on a YALMIP sdpvar %d x 1: %s', name, numel(x), err.message);
end
need((isa(e, 'sdpvar') || isnumeric(e)) && isscalar(e), ...
     sprintf('%s must return a scalar polynomial when called on an sdpvar.', name));
if isnumeric(e), deg = 0; else, deg = degree(e); end
try
    v = p(Xr);
catch err
    error('check_problem:handle', ['%s fails on a numeric %d x %d matrix (%s). Write it ' ...
          'column-wise, e.g. @(x) x(1,:).^2.'], name, size(Xr, 1), size(Xr, 2), err.message);
end
vc = zeros(1, size(Xr, 2));
for k = 1:size(Xr, 2), vc(k) = p(Xr(:, k)); end
need(isnumeric(v) && isequal(size(v), [1 size(Xr, 2)]) && max(abs(v - vc)) <= 1e-12*max(1, max(abs(vc))), ...
     sprintf(['%s is not column-wise: on an n x N matrix it must return the 1 x N values ' ...
              'at the columns. Use x(i,:) and .^ , .* (e.g. @(x) x(1,:).^2).'], name));
end

function need(ok, msg)
if ~ok, error('check_problem:invalid', '%s', msg); end
end

function v = getf(s, f, v)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); end
end
