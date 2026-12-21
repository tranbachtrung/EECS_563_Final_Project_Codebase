function rc = check_region(sys, X, ell, opts)
%CHECK_REGION  Check the compact-region and controlled-invariant assumptions on X.
%
%   rc = CHECK_REGION(sys, X, ell)
%   rc = CHECK_REGION(sys, X, ell, opts)
%
%   The bound of sos_one_step_lower_bound rests on two assumptions. The
%   compact-region assumption asks that X be compact with an Archimedean
%   description and that ell >= 0 be one of the g_i. The controlled-invariant
%   assumption asks that from every point of X some mode keep the state in X. sos_one_step_lower_bound,
%   fcs_mpc and switching_law call this function on every region they
%   receive, so that a bad region stops the run before any number is
%   reported. Called directly, it prints a summary of every check.
%
%   The checks, and what happens when one fails:
%
%     samples    Every point from X.sample satisfies g_i >= 0 and q_j = 0.
%                The sampled checks below are only as good as the sampler, so
%                a failure is an error.
%     compact    A small SOS program looks for the smallest R with
%                    R^2 - ||x||^2 = s_0 + sum_i s_i g_i + sum_j p_j q_j,
%                where the s_i are SOS and the p_j are free polynomials. Such
%                an R proves ||x|| <= R on X and makes the description
%                Archimedean. This check is a proof, not a test on samples. If
%                no R is found, it is an error; adding R^2 - ||x||^2 >= 0 to
%                X.g removes it.
%     ell >= 0   The stage cost is nonnegative at every sample. A negative
%                value is an error.
%     ell in g   ell is one of the X.g. Without it the SDP may be infeasible
%                at some orders d, but any bound it returns is still valid,
%                so this is only a warning.
%     invariant  From every sample, some mode keeps the next state in X
%                (check_controlled_invariant_sampled). A sample without such
%                a mode is a counterexample and an error. Passing is evidence,
%                not a proof.
%
%   Inputs
%     sys   the switched affine system (sys.n, sys.m, sys.A{u}, sys.b{u})
%     X     the region, with X.g, X.q and X.sample (the sampler is required)
%     ell   the stage cost
%     opts  (optional) struct with
%             archimedean  check compactness and the Archimedean description
%                          (default true)
%             invariance   check controlled invariance (default true)
%             nSamples     number of sampled points (default 4000)
%             seed         random seed for the samples (default 3); the global
%                          random number generator is restored afterwards
%             tol          tolerance of the sampled checks (default 1e-9)
%             solver       SDP solver for the compactness check (default 'mosek')
%             fatal        stop with an error when a check fails (default true).
%                          With false, failures are only listed in rc.problems.
%             verbose      print a short summary (default true)
%
%   Output   rc, a struct with
%     ok            true if no check failed
%     problems      the failed checks, as text (empty if none)
%     warnings      the nonfatal remarks, as text
%     samplesInX    true if every sample is in X; worstSample is the worst violation
%     archimedean   true if the compactness certificate was found (NaN if not checked)
%     R             the certified radius, ||x|| <= R on X (NaN if not found)
%     ellMin        the smallest sampled value of ell
%     ellInG        the index i of the X.g{i} that equals ell (0 if none does)
%     invariance    the result of check_controlled_invariant_sampled ([] if not checked)
%
%   Example (x+ = 0.5*x +/- 0.5 on X = [-1, 1] with ell = x^2)
%       sys = struct('n', 1, 'm', 2, 'A', {{0.5, 0.5}}, 'b', {{0.5, -0.5}});
%       ell = @(x) x(1,:).^2;
%       X   = struct('g', {{ell, @(x) 1 - x(1,:).^2}}, 'q', {{}}, ...
%                    'sample', @(Ns) 2*rand(1, Ns) - 1);
%       rc = check_region(sys, X, ell);        % certifies R = 1
%
%   See also check_controlled_invariant_sampled, check_problem.

if nargin < 4 || isempty(opts), opts = struct(); end
def = struct('archimedean', true, 'invariance', true, 'nSamples', 4000, 'seed', 3, ...
             'tol', 1e-9, 'solver', 'mosek', 'fatal', true, 'verbose', true);
f = fieldnames(def);
for k = 1:numel(f)
    if ~isfield(opts, f{k}) || isempty(opts.(f{k})), opts.(f{k}) = def.(f{k}); end
end

% Well-formed data first. A missing ell in X.g is handled below, as a warning
% of this function.
warnState = warning('off', 'check_problem:ellNotInG');
restoreWarn = onCleanup(@() warning(warnState));
info = check_problem(sys, X, ell);
clear restoreWarn

g = getf(X, 'g', {});
q = getf(X, 'q', {});
rc.problems = {};  rc.warnings = {};

% Samples of X.
if ~isfield(X, 'sample') || isempty(X.sample)
    error('check_region:sample', ['X.sample is needed to check the region. Give X a ' ...
          'sampler that returns points of X as columns.']);
end
st = rng;  rng(opts.seed);
P  = X.sample(opts.nSamples);
rng(st);
worst = 0;
for i = 1:numel(g), worst = max(worst, max(-g{i}(P))); end
for j = 1:numel(q), worst = max(worst, max(abs(q{j}(P)))); end
rc.worstSample = worst;
rc.samplesInX  = (worst <= opts.tol);
if ~rc.samplesInX
    rc.problems{end+1} = sprintf(['X.sample returns points outside X (worst violation %.2e). ' ...
                                  'Fix the sampler or the description of X.'], worst);
end

% ell >= 0 on X, and ell listed among the g_i.
rc.ellMin = min(ell(P));
if rc.ellMin < -opts.tol
    rc.problems{end+1} = sprintf('ell is negative on X (min %.2e over the samples).', rc.ellMin);
end
rc.ellInG = info.ellInG;
if rc.ellInG == 0
    rc.warnings{end+1} = ['ell is not one of X.g. The compact-region assumption lists ell >= 0 as g_1; ' ...
                          'without it the SDP may be infeasible for some d.'];
end

% Compactness and an Archimedean description, proved with a small SOS program.
rc.archimedean = NaN;  rc.R = NaN;
if opts.archimedean
    [rc.archimedean, rc.R] = certify_archimedean(sys, X, ell, opts.solver);
    if ~rc.archimedean
        rc.problems{end+1} = ['Could not certify that X is compact with an Archimedean ' ...
                              'description. Add R^2 - ||x||^2 >= 0 to X.g for a suitable R.'];
    end
end

% Controlled invariance, on samples.
rc.invariance = [];
if opts.invariance
    rc.invariance = check_controlled_invariant_sampled(sys, X, opts.nSamples, ...
                        struct('seed', opts.seed, 'tol', opts.tol));
    if ~rc.invariance.ok
        rc.problems{end+1} = sprintf(['X is not controlled invariant: from %d of %d sampled ' ...
            'states no mode stays in X (controlled-invariant assumption).'], rc.invariance.nViolations, opts.nSamples);
    end
end

rc.ok = isempty(rc.problems);

if opts.verbose
    name = '';  if isfield(X, 'name'), name = [' ' X.name]; end
    fprintf('Region check%s\n', name);
    fprintf('  samples in X            : %s (worst violation %.1e)\n', yesno(rc.samplesInX), rc.worstSample);
    if opts.archimedean
        fprintf('  compact, Archimedean    : %s (certified ||x|| <= R = %.4f)\n', yesno(rc.archimedean), rc.R);
    end
    fprintf('  ell >= 0 on samples     : %s (min %.2e)\n', yesno(rc.ellMin >= -opts.tol), rc.ellMin);
    fprintf('  ell listed in X.g       : %s\n', yesno(rc.ellInG > 0));
    if opts.invariance
        fprintf('  controlled invariant    : %s on %d samples (%d violations)\n', ...
                yesno(rc.invariance.ok), opts.nSamples, rc.invariance.nViolations);
    end
end
for k = 1:numel(rc.warnings), warning('check_region:warning', '%s', rc.warnings{k}); end
if ~rc.ok && opts.fatal
    error('check_region:failed', 'The region does not meet the assumptions:\n  - %s', ...
          strjoin(rc.problems, '\n  - '));
end
end

% =========================================================================
function [ok, R] = certify_archimedean(sys, X, ell, solver)
% Look for the smallest R with R^2 - ||x||^2 in the quadratic module of X.
% The coefficients of g and q are normalized first. The state is not scaled,
% so R is in the original units. The lowest admissible degree is tried first,
% then one degree higher.
[~, XS] = normalize_problem(sys, X, ell, ones(sys.n, 1));
g = getf(XS, 'g', {});
q = getf(XS, 'q', {});
x  = sdpvar(sys.n, 1);
gx = cellfun(@(p) p(x), g, 'UniformOutput', false);
qx = cellfun(@(p) p(x), q, 'UniformOutput', false);
dg = cellfun(@polydeg, gx);  dq = cellfun(@polydeg, qx);
t0 = max([1, ceil([dg, dq]/2)]);
ok = false;  R = NaN;
for t = t0:t0 + 1
    R2 = sdpvar(1, 1);
    expr = R2 - x.'*x;  F = [];  params = R2;
    for i = 1:numel(gx)
        [s, c, Fs] = multiplier(x, 2*(t - ceil(dg(i)/2)), true);
        expr = expr - s*gx{i};  params = [params; c];  F = [F, Fs]; %#ok<AGROW>
    end
    for j = 1:numel(qx)
        [p, c] = multiplier(x, 2*t - dq(j), false);
        expr = expr - p*qx{j};  params = [params; c]; %#ok<AGROW>
    end
    F   = [F, sos(expr)]; %#ok<AGROW>
    sol = solvesos(F, R2, sdpsettings('solver', solver, 'verbose', 0), params);
    if sol.problem == 0 && isfinite(value(R2)) && value(R2) > 0
        ok = true;  R = sqrt(value(R2));
        return
    end
end
end

function [p, c, F] = multiplier(x, deg, isSOS)
% As in sos_one_step_lower_bound, a multiplier of degree 0 is a plain number.
F = [];
if deg <= 0
    p = sdpvar(1, 1);  c = p;
    if isSOS, F = (p >= 0); end
else
    [p, c] = polynomial(x, deg);
    if isSOS, F = sos(p); end
end
end

function k = polydeg(p)
if isnumeric(p), k = 0; else, k = degree(p); end
end

function s = yesno(b)
if b, s = 'yes'; else, s = 'NO'; end
end

function v = getf(s, f, v)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); end
end
