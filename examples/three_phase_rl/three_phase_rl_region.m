function [X, Xmpc, scale] = three_phase_rl_region(spec, ell)
%THREE_PHASE_RL_REGION  The region X of the inverter example, built from a short description.
%
%   [X, Xmpc, scale] = THREE_PHASE_RL_REGION(spec, ell)
%
%   The state is x = [xi; z], with xi the 2-D current error and z the cosine
%   and sine of the electrical angle, so z lies on the unit circle. A region
%   bounds xi with one quadratic inequality and keeps the circle as an
%   equality:
%
%       spec.type = 'disk'     ||xi|| <= spec.Dxi
%                              g = Dxi^2 - xi'*xi            (the default is Dxi = 1.3)
%       spec.type = 'ellipse'  xi'*P*xi <= 1, with spec.P a symmetric
%                              positive definite 2-by-2 matrix
%                              g = 1 - xi'*P*xi
%       both                   q = ||z||^2 - 1
%
%   Two descriptions of the same set are returned:
%       X    : g = { ell, region },  q = { circle }   for the SOS bound. ell
%              comes first, so that ell >= 0 is one of the g_i.
%       Xmpc : g = { region },       q = { circle }   for the FCS-MPC, where
%              ell >= 0 adds nothing and Gurobi cannot use it because it is
%              not convex.
%   Both have a sampler, X.sample(Ns), which spreads Ns points uniformly over
%   the disk or ellipse, times the circle.
%
%   Whether a region is usable (compact, Archimedean, controlled invariant) is
%   decided by check_region, which the SOS bound and the FCS-MPC run on every
%   region. A region that is too small fails the invariance check, because the
%   inverter cannot keep the current error arbitrarily small.
%
%   Another kind of region is one more case below. It needs the inequality g
%   (written column-wise), a sampler that returns points inside it, and a
%   typical size of xi for the scaling.
%
%   Inputs
%     spec   the region description, usually par.region from three_phase_rl_params
%     ell    the stage cost from three_phase_rl_system
%   Outputs
%     X, Xmpc  the two descriptions above, each with g, q, sample and name
%     scale    4-by-1 typical size of each state, for normalize_problem. Set
%              sys.scale = scale before calling the tools.
%
%   Example
%       par = three_phase_rl_params();
%       [sys, ell] = three_phase_rl_system(par);
%       [X, Xmpc, sys.scale] = three_phase_rl_region(struct('type', 'ellipse', ...
%                                  'P', diag([1/1.3^2, 1/1.0^2])), ell);

circle = @(x) x(3,:).^2 + x(4,:).^2 - 1;

switch lower(spec.type)
    case 'disk'
        Dxi  = spec.Dxi;
        need(isscalar(Dxi) && Dxi > 0, 'spec.Dxi must be a positive number.');
        D2   = Dxi^2;
        g    = @(x) D2 - x(1,:).^2 - x(2,:).^2;
        L    = Dxi;                               % the radius, a scalar (see sample_region)
        name = sprintf('disk ||xi|| <= %g', Dxi);
        half = [Dxi; Dxi];
    case 'ellipse'
        P = spec.P;
        need(isequal(size(P), [2 2]) && norm(P - P.', inf) <= 1e-12*norm(P, inf) && all(eig(P) > 0), ...
             'spec.P must be a symmetric positive definite 2-by-2 matrix.');
        P    = (P + P.')/2;
        g    = @(x) 1 - P(1,1)*x(1,:).^2 - 2*P(1,2)*x(1,:).*x(2,:) - P(2,2)*x(2,:).^2;
        L    = sqrtm(inv(P));                     % maps the unit disk onto the ellipse
        name = sprintf('ellipse xi''*P*xi <= 1, P = %s', mat2str(P, 4));
        half = sqrt(diag(inv(P)));                % half-widths of the ellipse along xi_1, xi_2
    otherwise
        error('three_phase_rl_region:type', 'Unknown region type ''%s''. Use ''disk'' or ''ellipse''.', spec.type);
end

X.g      = {ell, g};
X.q      = {circle};
X.sample = @(Ns) sample_region(Ns, L);
X.name   = [name ', ||z|| = 1 (with ell)'];

Xmpc      = X;
Xmpc.g    = {g};
Xmpc.name = [name ', ||z|| = 1'];

scale = [half; 1; 1];
end

% =========================================================================
function P = sample_region(Ns, L)
% Ns points: xi uniform on the region, theta uniform on [0, 2*pi). The unit
% disk is mapped onto the region by L, which keeps the distribution uniform.
% For a disk, L is the radius and scales the radius before the angle is
% applied. Merging the two branches would give the same distribution but
% different rounding, and so different initial conditions in the experiments.
if isscalar(L)
    rad = L*sqrt(rand(1, Ns));
    ang = 2*pi*rand(1, Ns);
    xi  = [rad.*cos(ang); rad.*sin(ang)];
else
    rad = sqrt(rand(1, Ns));
    ang = 2*pi*rand(1, Ns);
    xi  = L*[rad.*cos(ang); rad.*sin(ang)];
end
th = 2*pi*rand(1, Ns);
P  = [xi; cos(th); sin(th)];
end

function need(ok, msg)
if ~ok, error('three_phase_rl_region:spec', '%s', msg); end
end
