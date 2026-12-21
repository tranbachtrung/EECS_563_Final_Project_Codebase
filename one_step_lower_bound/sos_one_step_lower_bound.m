function out = sos_one_step_lower_bound(sys, X, ell, d, opts)
%SOS_ONE_STEP_LOWER_BOUND  Certified lower bound on the optimal average cost.
%
%   out = SOS_ONE_STEP_LOWER_BOUND(sys, X, ell, d)
%   out = SOS_ONE_STEP_LOWER_BOUND(sys, X, ell, d, opts)
%
%   The system x_{k+1} = A_u x_k + b_u may use any mode u in 1..m at every
%   step, must keep its state in the region X, and pays the stage cost ell(x)
%   at each step. rho* is the best average cost that any switching sequence
%   achieves. This function computes rho^(d) <= rho* by solving the SDP
%
%       maximize rho  such that, for every mode u,
%       ell(x) + h(A_u x + b_u) - h(x) - rho  lies in the quadratic module of X_u,
%
%   where X_u is the part of X that mode u maps back into X. The certificate h
%   is a polynomial of degree 2d with zero constant term, a relaxation of the
%   relative value function. The quadratic module holds the polynomials
%   s_0 + sum_i s_i g_ui + sum_j p_j q_uj with SOS s_i, free p_j and every
%   product of degree at most 2d; membership proves that the residual is
%   nonnegative on X_u. rho^(d) does not decrease as d grows.
%
%   X.g and X.q are used exactly as given. Nothing is added or removed, not
%   even repeated constraints such as q o f_u = q. Before solving, X goes to
%   check_region, which stops with an error unless X is compact with an
%   Archimedean description, ell >= 0 on X, and X is controlled invariant on
%   samples. If ell is missing from X.g, there is only a warning, since the
%   SDP may then be infeasible at some d. X.sample is therefore required.
%
%   Inputs
%     sys   the system: sys.n (state size), sys.m (number of modes),
%           sys.A{u} (n-by-n), sys.b{u} (n-by-1). Optionally sys.scale
%           (n-by-1), the typical size of each state, used for rescaling.
%     X     the region: X.g = {@(x) ...} with g_i(x) >= 0, X.q = {@(x) ...}
%           with q_j(x) = 0, and X.sample = @(Ns) ..., which returns Ns points
%           of X as columns (used by the region check and by out.minres).
%     ell   the stage cost, a polynomial that is >= 0 on X.
%           Every handle is written column-wise, e.g. @(x) x(1,:).^2 + x(2,:).^2,
%           so that it works on a YALMIP sdpvar and on an array of points.
%     d     the relaxation order. h has degree 2d, so 2d must be at least the
%           largest degree among ell, g_i and q_j.
%     opts  (optional) struct; a missing field takes its default:
%             solver       'mosek'    SDP solver, called through YALMIP
%             verbose      0          1 prints the solver log. MOSEK's primal and
%                                     dual violations (pinf, dinf) are read from
%                                     that log, so they are NaN when this is 0.
%             scale        sys.scale  state scaling for normalize_problem
%             composition  'matrix'   how h(A_u x + b_u) is built. 'matrix' uses
%                                     compose_matrix and is fast. 'yalmip' lets
%                                     YALMIP expand it with monolist, which is
%                                     slow but serves as an independent check.
%             nSamples     20000      number of sampled states for out.minres
%             checkRegion  true       run check_region on X first. Turn this off
%                                     only when X has already been checked.
%
%   Output  out, a struct with
%     d          the relaxation order
%     rho        the certified lower bound rho^(d), in the original units
%     rhoScaled  the same number in the rescaled problem (rho = rhoScaled/kappa)
%     h          @(x) the certificate h, in original coordinates (x is n-by-N)
%     hCoef      coefficients of h in scaled coordinates, constant term first (= 0)
%     hExp       the matching exponents, one row per monomial
%     scaleInfo  what normalize_problem returned (s, kappa, ...)
%     status     YALMIP's status code (0 means solved), and info, its message
%     feasible   true when status is 0
%     time       wall time of the solvesos call in seconds (YALMIP and solver)
%     solvertime time spent inside the solver alone
%     timeBuild  time spent building the polynomial expressions beforehand
%     sosres     largest coefficient mismatch in the SOS decompositions, as
%                reported by solvesos (rescaled problem)
%     sosresRel  sosres divided by rhoScaled
%     minres     the smallest residual ell + h o f_u - h - rho over the sampled
%                points of each X_u (rescaled problem). A value >= 0 means the
%                certificate holds at every sample. NaN without X.sample.
%     pinf, dinf MOSEK's largest primal and dual violation, read from its log
%                (NaN if unavailable). They follow MOSEK's convention; YALMIP
%                passes it the dual form of the problem.
%     size       one_step_sdp_size for this problem, plus gramSizesSolver, the
%                Gram matrix sizes YALMIP actually used
%     regionCheck  what check_region found (empty if it was skipped)
%
%   Example (x+ = 0.5*x +/- 0.5 on X = [-1, 1] with ell = x^2; here rho* = 1/9)
%       sys = struct('n', 1, 'm', 2, 'A', {{0.5, 0.5}}, 'b', {{0.5, -0.5}});
%       ell = @(x) x(1,:).^2;
%       X   = struct('g', {{ell, @(x) 1 - x(1,:).^2}}, 'q', {{}}, ...
%                    'sample', @(Ns) 2*rand(1, Ns) - 1);
%       out = sos_one_step_lower_bound(sys, X, ell, 1);
%       out.rho                          % 0.1111
%
%   See also check_region, normalize_problem, compose_matrix, one_step_sdp_size.

if nargin < 5 || isempty(opts), opts = struct(); end
opts = set_defaults(opts, sys);
if ~isscalar(d), error('sos_one_step_lower_bound:order', 'd must be a scalar; loop over orders.'); end
check_problem(sys, X, ell, d);
regionCheck = [];
if opts.checkRegion
    regionCheck = check_region(sys, X, ell, struct('verbose', false, 'solver', opts.solver));
end

tBuild = tic;
[sysS, XS, ellS, sc] = normalize_problem(sys, X, ell, opts.scale);
n = sys.n;  m = sys.m;
gS = getf(XS, 'g', {});
qS = getf(XS, 'q', {});

% h(x) = c'*v(x) with no constant term, so v(1) = 1 is skipped.
x   = sdpvar(n, 1);
Pm  = monpowers(n, 2*d);
v   = monolist(x, 2*d);                  % same monomial order as monpowers
if numel(v) ~= size(Pm, 1)
    error('sos_one_step_lower_bound:monomials', 'monolist and monpowers disagree.');
end
cf  = sdpvar(size(Pm, 1) - 1, 1);
rho = sdpvar(1, 1);

% One entry per mode: the map f_u and the constraints that describe X_u
% (those of X, and those of X composed with f_u).
lx = ellS(x);
gx = cellfun(@(p) p(x), gS, 'UniformOutput', false);
qx = cellfun(@(p) p(x), qS, 'UniformOutput', false);
modes = struct('A', {}, 'b', {}, 'g', {}, 'q', {});
for u = 1:m
    fu = sysS.A{u}*x + sysS.b{u};
    modes(u).A = sysS.A{u};
    modes(u).b = sysS.b{u};
    modes(u).g = [gx, cellfun(@(p) p(fu), gS, 'UniformOutput', false)];
    modes(u).q = [qx, cellfun(@(p) p(fu), qS, 'UniformOutput', false)];
end
[F, mparams] = assemble_certificate(x, v, Pm, cf, rho, d, lx, modes, opts.composition);
params = [rho; cf; mparams];
timeBuild = toc(tBuild);

% Solve. The solver log is also recorded with diary, because MOSEK's primal and
% dual violations are only available from that log. The diary settings are
% restored afterwards.
ops  = sdpsettings('solver', opts.solver, 'verbose', opts.verbose);
logf = [tempname '.log'];
dOld = get(0, 'Diary');  fOld = get(0, 'DiaryFile');
diary(logf);
cl = onCleanup(@() restore_diary(dOld, fOld, logf));
t0 = tic;
[sol, ~, Q, res] = solvesos(F, -rho, ops, params);
tSolve = toc(t0);
diary off
mlog = fileread(logf);
clear cl

% Collect the results.
out.d          = d;
out.rhoScaled  = value(rho);
out.rho        = out.rhoScaled/sc.kappa;
out.hCoef      = [0; value(cf)];
out.hExp       = Pm;
out.scaleInfo  = sc;
% h in original coordinates and units: for each column x,
% h(x) = sum_k hC(k) * prod_i (x_i/s_i)^hE(k,i) / kappa. The handle uses only
% built-in functions, so it also works in parfor workers and after load.
hC = out.hCoef;  hE = Pm;  s = sc.s;  kap = sc.kappa;  nm = size(Pm, 1);
out.h          = @(x) (hC.' * reshape(prod(permute(x./s, [1 3 2]).^(hE.'), 1), nm, [])) / kap;
out.status     = sol.problem;
out.info       = sol.info;
out.feasible   = (sol.problem == 0);
out.time       = tSolve;
out.solvertime = getf(sol, 'solvertime', NaN);
out.timeBuild  = timeBuild;
out.sosres     = max(abs(res(:)));
out.sosresRel  = out.sosres/out.rhoScaled;
out.minres     = sampled_min_residual(sysS, XS, ellS, out, opts.nSamples);
out.pinf       = mosek_viol(mlog, 'Primal');
out.dinf       = mosek_viol(mlog, 'Dual');
out.size       = one_step_sdp_size(sys, X, ell, d);
out.size.gramSizesSolver = gram_sizes(Q);
out.regionCheck = regionCheck;
end

% =========================================================================
function [F, params] = assemble_certificate(x, v, Pm, cf, rho, d, lx, modes, composition)
% Build the SOS constraints: for every mode u,
%       ell(x) + h(A_u*x + b_u) - h(x) - rho   in the quadratic module of X_u,
% where modes(u).g >= 0 and modes(u).q = 0 describe X_u.
F = [];  params = [];
h = cf.'*v(2:end);
for u = 1:numel(modes)
    switch lower(composition)
        case 'matrix'                    % numeric substitution, fast
            T  = compose_matrix(Pm, modes(u).A, modes(u).b);
            hf = cf.'*(T(2:end, :)*v);
        case 'yalmip'                    % symbolic expansion, slow but independent
            vf = monolist(modes(u).A*x + modes(u).b, 2*d);
            hf = cf.'*vf(2:end);
        otherwise
            error('sos_one_step_lower_bound:composition', ...
                  'opts.composition must be ''matrix'' or ''yalmip''.');
    end
    expr = lx + hf - h - rho;
    for i = 1:numel(modes(u).g)          % an SOS multiplier for each inequality
        gi = modes(u).g{i};
        [s, sc, Fs] = multiplier(x, 2*(d - ceil(polydeg(gi)/2)), true);
        expr   = expr - s*gi;
        params = [params; sc];   F = [F, Fs];          %#ok<AGROW>
    end
    for j = 1:numel(modes(u).q)          % a free multiplier for each equality
        qj = modes(u).q{j};
        [p, pc] = multiplier(x, 2*d - polydeg(qj), false);
        expr   = expr - p*qj;
        params = [params; pc];                         %#ok<AGROW>
    end
    F = [F, sos(expr)];                                %#ok<AGROW>
end
end

function [p, c, F] = multiplier(x, deg, isSOS)
% A multiplier polynomial of the given degree. At degree 0 it is a plain
% number, nonnegative for an SOS multiplier, rather than a 1-by-1 Gram matrix.
F = [];
if deg <= 0
    p = sdpvar(1, 1);  c = p;
    if isSOS, F = (p >= 0); end
else
    [p, c] = polynomial(x, deg);
    if isSOS, F = sos(p); end
end
end

% =========================================================================
function r = sampled_min_residual(sysS, XS, ellS, out, Ns)
% Smallest value of ell + h o f_u - h - rho over sampled points of each X_u,
% in the rescaled problem. The samples use a fixed seed, and the global random
% number generator is restored afterwards.
sampleSeed = 12345;         % any fixed value; it only makes minres reproducible
r = NaN;
if ~isfield(XS, 'sample') || isempty(XS.sample) || Ns < 1, return; end
st = rng;  rng(sampleSeed);
Xs = XS.sample(Ns);
rng(st);
gS = getf(XS, 'g', {});
hv = @(Y) out.hCoef.'*monvals(out.hExp, Y);
hX = hv(Xs);  lX = ellS(Xs);  inX = in_region(gS, Xs);
r  = inf;
for u = 1:sysS.m
    Y  = sysS.A{u}*Xs + sysS.b{u};
    in = inX & in_region(gS, Y);                    % the samples that lie in X_u
    if any(in)
        r = min(r, min(lX(in) + hv(Y(:, in)) - hX(in) - out.rhoScaled));
    end
end
end

function in = in_region(g, Y)
% True for the columns of Y at which every g_i is nonnegative.
in = true(1, size(Y, 2));
for i = 1:numel(g), in = in & (g{i}(Y) >= 0); end
end

function V = monvals(P, X)
% Evaluate every monomial (rows of P) at every point (columns of X).
V = ones(size(P, 1), size(X, 2));
for j = 1:size(P, 2), V = V .* (X(j, :).^P(:, j)); end
end

% =========================================================================
function v = mosek_viol(mlog, kind)
% The largest number after "Viol." on the last "Primal." or "Dual." line of
% MOSEK's solution summary. NaN if the log has no such line.
v = NaN;
L = regexp(mlog, ['^\s*' kind '\.\s+obj:[^\n]*Viol\.([^\n]*)'], 'tokens', 'lineanchors');
if isempty(L), return; end
v = max(str2double(regexp(L{end}{1}, '[-+\d.]+e[-+]\d+', 'match')));
end

function restore_diary(dOld, fOld, logf)
diary off
set(0, 'DiaryFile', fOld);
if strcmp(dOld, 'on'), diary on; end
if exist(logf, 'file'), delete(logf); end
end

function sz = gram_sizes(Q)
% Sizes of the Gram matrices solvesos returned, largest first ([] if unknown).
sz = [];
try
    stack = {Q};
    while ~isempty(stack)
        e = stack{end};  stack(end) = [];
        if iscell(e), stack = [stack, reshape(e, 1, [])]; %#ok<AGROW>
        elseif isnumeric(e) && ~isempty(e), sz(end+1) = size(e, 1); %#ok<AGROW>
        end
    end
    sz = sort(sz, 'descend');
catch
    sz = [];
end
end

% =========================================================================
function k = polydeg(p)
if isnumeric(p), k = 0; else, k = degree(p); end
end

function v = getf(s, f, v)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); end
end

function opts = set_defaults(opts, sys)
def = struct('solver', 'mosek', 'verbose', 0, 'scale', [], ...
             'composition', 'matrix', 'nSamples', 20000, 'checkRegion', true);
if isfield(sys, 'scale'), def.scale = sys.scale; end
f = fieldnames(def);
for k = 1:numel(f)
    if ~isfield(opts, f{k}) || isempty(opts.(f{k})), opts.(f{k}) = def.(f{k}); end
end
end
