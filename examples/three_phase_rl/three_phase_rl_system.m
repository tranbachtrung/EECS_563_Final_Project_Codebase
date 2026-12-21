function [sys, ell, ex] = three_phase_rl_system(par)
%THREE_PHASE_RL_SYSTEM  The inverter with RL load as a switched affine system, with its stage cost.
%
%   [sys, ell, ex] = THREE_PHASE_RL_SYSTEM(par)
%
%   This file holds the parts of the problem that are the same in every
%   experiment, the dynamics and the cost. The region X is built separately
%   by three_phase_rl_region, so other regions need no change here.
%
%   The state is the tracking error xi = i_dq - i_dq,ref and the electrical
%   angle theta. Forward-Euler discretization of the RL dynamics gives
%
%       xi+    = Ad*xi + Ts*Vbus/L * Gamma(theta)*u + Ts*Ac*iref
%       theta+ = theta + w*Ts
%
%   where u in {0,1}^3 are the switch positions and Gamma(theta) is the
%   abc-to-dq transformation. Because Gamma depends on theta, this is not a
%   switched affine system. With z = [cos(theta); sin(theta)] it becomes one:
%   z rotates, z+ = M*z, and Gamma(theta)*u = C_u*z. For x = [xi; z],
%
%       x+ = A_u*x + b_u,   A_u = [Ad  B_u; 0  M],   b_u = [Ts*Ac*iref; 0],
%       B_u = Ts*Vbus/L * C_u,   C_u = 2/3 * [iota eta; eta -iota],
%       eta = u_a - (u_b + u_c)/2,   iota = sqrt(3)/2 * (u_c - u_b).
%
%   The switch states [0 0 0] and [1 1 1] both apply zero voltage and give the
%   same A_u and b_u. Only [0 0 0] is kept, which leaves m = 7 modes. Mode u
%   is the switch state sys.modeInfo.sw(u,:) = dec2bin(u-1, 3).
%
%   The cost is ell(x) = ||xi||^2 / ||iref||^2, so its long-run average is the
%   squared THD.
%
%   Input    par from three_phase_rl_params
%   Outputs
%     sys   n = 4, m = 7, A{u}, b{u}, modeInfo.sw (the 7 switch states) and
%           modeInfo.labels ('000', '001', ...). sys.scale is not set here,
%           because it depends on the region; three_phase_rl_region returns it.
%     ell   the stage cost. It works on a YALMIP sdpvar and on a 4-by-N array
%           of points.
%     ex    helpers for this example:
%             toState(xi, th)       builds x = [xi; cos th; sin th] (columns allowed)
%             [xi, th] = fromState(x)
%             gamma(th)             the 2-by-3 matrix Gamma(theta)
%             eulerStep(xi, th, s)  one step of the Euler model, returns [xi+; th+]
%             modeOf(s)             the mode that applies switch state s
%                                   ([1 1 1] maps to mode 1, like [0 0 0])
%
%   Example
%       par = three_phase_rl_params();
%       [sys, ell, ex] = three_phase_rl_system(par);
%       [X, Xmpc, sys.scale] = three_phase_rl_region(par.region, ell);
%       x  = ex.toState([0.2; 0.1], 0.3);
%       xp = sys.A{4}*x + sys.b{4};      % mode 4 is switch state [0 1 1]

sw = dec2bin(0:6, 3) - '0';            % one row [u_a u_b u_c] per mode; [1 1 1] left out
sys.n = 4;
sys.m = size(sw, 1);
sys.A = cell(sys.m, 1);
sys.b = cell(sys.m, 1);
for u = 1:sys.m
    eta  = sw(u, 1) - 0.5*(sw(u, 2) + sw(u, 3));
    iota = sqrt(3)/2*(sw(u, 3) - sw(u, 2));
    Cu   = (2/3)*[iota eta; eta -iota];             % so that Gamma(theta)*u = C_u*z
    sys.A{u} = [par.Ad, par.kv*Cu; zeros(2), par.M];
    sys.b{u} = [par.bxi; 0; 0];
end
sys.modeInfo.sw     = sw;
sys.modeInfo.labels = cellstr(dec2bin(0:6, 3)).';

normI2 = par.normI2;
ell    = @(x) (x(1,:).^2 + x(2,:).^2)/normI2;

ex.toState   = @(xi, th) [xi; cos(th(:).'); sin(th(:).')];
ex.fromState = @from_state;
ex.gamma     = @gamma_dq;
ex.eulerStep = @(xi, th, s) [par.Ad*xi + par.kv*gamma_dq(th)*s(:) + par.bxi; th + par.w*par.Ts];
ex.modeOf    = @(s) mode_of(s, sw);
end

% =========================================================================
function G = gamma_dq(a)
% The abc-to-dq transformation Gamma at angle a.
G = (2/3)*[sin(a) sin(a - 2*pi/3) sin(a + 2*pi/3);
           cos(a) cos(a - 2*pi/3) cos(a + 2*pi/3)];
end

function [xi, th] = from_state(x)
% Split x = [xi; cos th; sin th] into xi and the angle th (columns allowed).
xi = x(1:2, :);
th = atan2(x(4, :), x(3, :));
end

function u = mode_of(s, sw)
s = round(s(:)).';
if all(s == 1), s = [0 0 0]; end                % same voltage as [0 0 0]
u = find(all(sw == s, 2));
end
