function S = one_step_sdp_size(sys, X, ell, d)
%ONE_STEP_SDP_SIZE  Size of the SDP solved by sos_one_step_lower_bound.
%
%   S = ONE_STEP_SDP_SIZE(sys, X, ell, d)    d can be one order or a list
%   ONE_STEP_SDP_SIZE(sys, X, ell, d)        with no output, prints a table
%
%   The SDP is counted without being built. For every mode u, the set X_u is
%   described by the g_i and q_j as given plus their compositions with f_u,
%   which makes 2*n_g inequalities and 2*n_q equalities per mode. The decision
%   variables are rho, the coefficients c of h (with the constant term fixed
%   to zero), one Gram matrix per SOS multiplier and one coefficient vector
%   per free multiplier. With s(t) = nchoosek(n+t, t),
%
%       variables   s(2d) + sum over u of ( sum_i s(d_ui)(s(d_ui)+1)/2 + sum_j s(e_uj) )
%       equalities  m * s(2d)            (one per monomial of each residual)
%       LMIs        m * (2*n_g + 1)      the Gram matrices, of size s(d_ui)
%
%   where d_u0 = d, d_ui = d - ceil(deg g_ui / 2) and e_uj = 2d - deg q_uj.
%   The leading s(2d) counts rho and the s(2d)-1 free entries of c. The
%   degrees of the composed constraints are computed, not assumed.
%
%   These are the sizes of the SDP as formulated. YALMIP may remove some
%   monomials (Newton polytope reduction) before it calls the solver, so the
%   solver can see a slightly smaller problem.
%
%   Inputs
%     sys, X, ell   the problem, as in sos_one_step_lower_bound. X is counted
%                   as given, so repeated constraints count too.
%     d             one or more admissible orders
%
%   Output   S, one struct per order, with fields
%     d, n, m, ng, nq
%     nVar, nEq, nLMI   the totals above
%     lmiSizes          m-by-(2n_g+1) sizes of the Gram matrices
%     largestLMI        the largest of those
%     nRho, nC          1 and s(2d)-1
%     nGram, nFree      number of Gram-matrix entries and free-multiplier entries
%
%   Example (x+ = 0.5*x +/- 0.5 on X = [-1, 1] with ell = x^2)
%       sys = struct('n', 1, 'm', 2, 'A', {{0.5, 0.5}}, 'b', {{0.5, -0.5}});
%       ell = @(x) x(1,:).^2;
%       X   = struct('g', {{ell, @(x) 1 - x(1,:).^2}}, 'q', {{}}, ...
%                    'sample', @(Ns) 2*rand(1, Ns) - 1);
%       one_step_sdp_size(sys, X, ell, 1:3)

info = check_problem(sys, X, ell, d);
n = sys.n;  m = sys.m;
g = getf(X, 'g', {});
q = getf(X, 'q', {});
ng = numel(g);  nq = numel(q);

% Degrees of the constraints describing each X_u: first the originals, then
% the same constraints composed with f_u.
x = sdpvar(n, 1);
degGu = zeros(m, 2*ng);  degQu = zeros(m, 2*nq);
for u = 1:m
    fu = sys.A{u}*x + sys.b{u};
    degGu(u, :) = [info.degG, arrayfun(@(i) polydeg(g{i}(fu)), 1:ng)];
    degQu(u, :) = [info.degQ, arrayfun(@(j) polydeg(q{j}(fu)), 1:nq)];
end

s   = @(t) nchoosek(n + t, t);
tri = @(k) k.*(k + 1)/2;                % free entries of a symmetric k-by-k matrix
S   = struct([]);
for k = 1:numel(d)
    dk   = d(k);
    dui  = [dk*ones(m, 1), dk - ceil(degGu/2)];
    euj  = 2*dk - degQu;
    sz   = arrayfun(s, dui);
    nFr  = sum(arrayfun(s, euj(:)));
    r.d = dk;  r.n = n;  r.m = m;  r.ng = ng;  r.nq = nq;
    r.nRho       = 1;
    r.nC         = s(2*dk) - 1;
    r.nGram      = sum(tri(sz(:)));
    r.nFree      = nFr;
    r.nVar       = r.nRho + r.nC + r.nGram + r.nFree;
    r.nEq        = m*s(2*dk);
    r.nLMI       = numel(sz);
    r.lmiSizes   = sz;
    r.largestLMI = max(sz(:));
    S = [S, r]; %#ok<AGROW>
end

if nargout == 0
    fprintf('n = %d, m = %d, n_g = %d, n_q = %d, %d LMIs\n', n, m, ng, nq, S(1).nLMI);
    fprintf('%3s %12s %12s %14s\n', 'd', 'variables', 'equalities', 'largest LMI');
    for k = 1:numel(S)
        fprintf('%3d %12d %12d %8d x %-4d\n', S(k).d, S(k).nVar, S(k).nEq, ...
                S(k).largestLMI, S(k).largestLMI);
    end
    clear S
end
end

function k = polydeg(p)
if isnumeric(p), k = 0; else, k = degree(p); end
end

function v = getf(s, f, v)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); end
end
