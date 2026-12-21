function [nu, info] = three_phase_rl_baseline(par)
%THREE_PHASE_RL_BASELINE  The analytic lower bound nu of [Do 2026] for the inverter.
%
%   [nu, info] = THREE_PHASE_RL_BASELINE(par)
%
%   The bound is evaluated on the Euler model in (xi, theta), not on the
%   4-state model with z = [cos(theta); sin(theta)]:
%
%       nu    = eps_l * eps_b^2 / (1 + phi)^2
%       eps_l = 1/||iref||^2                  (ell(x) >= eps_l*||xi||^2)
%       phi   = ||Ad||                        (largest Lipschitz constant)
%       eps_b = Ts * min(eta, |2*Vbus/(3L) - eta|)   (smallest offset, taking
%               the electrical angle into account)
%       eta   = ||iref|| * sqrt((r/L)^2 + w^2)
%
%   With the default parameters this gives eps_b = 0.2152 A, phi = 0.9711,
%   nu = 4.77e-4 and sqrt(nu) = 2.18 %.
%
%   Input    par from three_phase_rl_params
%   Outputs  nu, a lower bound on the average cost, and info with the fields
%            eta, eps_b, phi, eps_l, nu and thd = sqrt(nu)
%
%   Example
%       nu = three_phase_rl_baseline(three_phase_rl_params());
%       fprintf('sqrt(nu) = %.2f %%\n', 100*sqrt(nu));    % 2.18 %

info.eta   = norm(par.iref)*sqrt((par.r/par.L)^2 + par.w^2);
info.eps_b = par.Ts*min(info.eta, abs(2*par.Vbus/(3*par.L) - info.eta));
info.phi   = norm(par.Ad);
info.eps_l = 1/par.normI2;
nu         = info.eps_l*info.eps_b^2/(1 + info.phi)^2;
info.nu    = nu;
info.thd   = sqrt(nu);
end
