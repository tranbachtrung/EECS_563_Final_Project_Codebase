function [sysS, XS, ellS, info] = normalize_problem(sys, X, ell, s)
%NORMALIZE_PROBLEM  Rescale a problem so that its numbers are of order one.
%
%   [sysS, XS, ellS, info] = NORMALIZE_PROBLEM(sys, X, ell)
%   [sysS, XS, ellS, info] = NORMALIZE_PROBLEM(sys, X, ell, s)
%
%   Interior-point solvers lose accuracy when some coefficients are around
%   1e-3 and others around 1. This function rescales the problem in two exact
%   steps. Neither step changes the set X, the certified bound, or the mode
%   the FCS-MPC picks.
%
%   1. Scale the state as x = S*xt with S = diag(s). The dynamics become
%      At_u = S\A_u*S and bt_u = S\b_u, and every polynomial p becomes
%      pt(xt) = p(S*xt).
%   2. Divide each of the scaled g_i, q_j and ell by its largest absolute
%      coefficient. For the constraints this leaves X unchanged. The cost is
%      multiplied by a positive number kappa, so a bound computed on the
%      scaled problem converts back as
%
%          rho = rho_scaled / kappa.
%
%   Inputs
%     sys   the switched affine system (sys.n, sys.m, sys.A{u}, sys.b{u}, and
%           optionally sys.scale)
%     X     the region: X.g (g_i(x) >= 0), X.q (q_j(x) = 0), optional X.sample
%     ell   the stage cost
%           All handles must be written column-wise (see check_problem).
%     s     (optional) n-by-1 positive scaling. Without it, sys.scale is used,
%           or no scaling at all if sys.scale is missing.
%
%   Outputs
%     sysS  the scaled system, with sysS.scale = ones(n,1)
%     XS    the scaled region. If X.sample exists, XS.sample returns scaled points.
%     ellS  the scaled and normalized stage cost
%     info  a struct with
%             s           the scaling used (x = s .* xt)
%             kappa       the cost factor, ellS(xt) = kappa * ell(s .* xt)
%             gScale      gS_i(xt) = g_i(s .* xt) * gScale(i)
%             qScale      the same for each q_j
%             toScaled    @(x) x ./ s
%             toOriginal  @(xt) xt .* s
%
%   Example (x+ = 0.5*x +/- 0.5 on X = [-1, 1] with ell = x^2, scaled by s = 2)
%       sys = struct('n', 1, 'm', 2, 'A', {{0.5, 0.5}}, 'b', {{0.5, -0.5}});
%       ell = @(x) x(1,:).^2;
%       X   = struct('g', {{ell, @(x) 1 - x(1,:).^2}}, 'q', {{}}, ...
%                    'sample', @(Ns) 2*rand(1, Ns) - 1);
%       [sysS, XS, ellS, info] = normalize_problem(sys, X, ell, 2);
%       info.kappa                     % 0.25, since ell(2*xt) = 4*xt^2

n = sys.n;
if nargin < 4 || isempty(s)
    if isfield(sys, 'scale') && ~isempty(sys.scale), s = sys.scale;
    else,                                             s = ones(n, 1);
    end
end
s = s(:);
if numel(s) ~= n || any(~isfinite(s)) || any(s <= 0)
    error('normalize_problem:scale', 's must be a positive %d x 1 vector.', n);
end
S  = diag(s);
Si = diag(1./s);                      % S is diagonal, so this inverse is exact

% Dynamics.
sysS = sys;
for u = 1:sys.m
    sysS.A{u} = Si*sys.A{u}*S;
    sysS.b{u} = Si*sys.b{u};
end
sysS.scale = ones(n, 1);

% The polynomials of X and the cost.
x = sdpvar(n, 1);
[ellS, cmax]  = scale_poly(ell, S, x);
info.kappa    = 1/cmax;

XS = X;
g  = getf(X, 'g', {});
q  = getf(X, 'q', {});
XS.g = cell(size(g));   info.gScale = zeros(1, numel(g));
XS.q = cell(size(q));   info.qScale = zeros(1, numel(q));
for i = 1:numel(g)
    [XS.g{i}, cmax]  = scale_poly(g{i}, S, x);
    info.gScale(i)   = 1/cmax;
end
for j = 1:numel(q)
    [XS.q{j}, cmax]  = scale_poly(q{j}, S, x);
    info.qScale(j)   = 1/cmax;
end
if isfield(X, 'sample') && ~isempty(X.sample)
    smp       = X.sample;
    XS.sample = @(Ns) Si*smp(Ns);
end

info.s          = s;
info.toScaled   = @(x)  x  ./ s;
info.toOriginal = @(xt) xt .* s;
end

% =========================================================================
function [pS, cmax] = scale_poly(p, S, x)
% Return pS(xt) = p(S*xt) divided by its largest absolute coefficient.
e = p(S*x);
if isa(e, 'sdpvar'), c = full(getbase(e)); else, c = e; end
cmax = max(abs(c(:)));
if ~(cmax > 0)
    error('normalize_problem:zero', 'A polynomial of the problem is identically zero.');
end
pS = @(xt) p(S*xt) / cmax;
end

function v = getf(s, f, v)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); end
end
