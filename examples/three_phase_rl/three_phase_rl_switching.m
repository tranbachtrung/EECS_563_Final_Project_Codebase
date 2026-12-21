function sw = three_phase_rl_switching(u, sys, Ts)
%THREE_PHASE_RL_SWITCHING  Switch positions of a mode sequence, and how often each phase switches.
%
%   sw = THREE_PHASE_RL_SWITCHING(u, sys, Ts)
%
%   Each mode applies one voltage vector. Every nonzero voltage comes from
%   exactly one switch state, and zero voltage comes from either [0 0 0] or
%   [1 1 1]. At each step, the one of the two that needs fewer switch changes
%   from the state of the step before is used, starting from [0 0 0]. The two never
%   tie: after a state with k ones, it takes k changes to reach [0 0 0] and
%   3-k to reach [1 1 1]. The choice does not change the voltage, so the
%   trajectory is the same either way; only the switch count differs.
%
%   Switch changes are counted per phase, and the switching frequency of
%   phase p is f_sw,p = n_p / (2*Nsim*Ts). One off-on-off cycle is one
%   switching period, so f_sw,p is at most 1/(2*Ts).
%
%   Inputs
%     u    1-by-Nsim modes, e.g. res.u from simulate_closed_loop
%     sys  from three_phase_rl_system (only sys.modeInfo.sw is used)
%     Ts   the sampling period in seconds
%
%   Output   sw, a struct with
%     states    the 3-by-Nsim switch states applied (phases a, b, c)
%     nSw       the number of switch changes per phase, 3-by-1
%     fswPhase  the switching frequency per phase in Hz, 3-by-1
%     fsw       their mean, in Hz
%     uInit     the assumed state before the first step, [0 0 0]'
%
%   Example
%       par = three_phase_rl_params();
%       sys = three_phase_rl_system(par);
%       sw  = three_phase_rl_switching([7 1 7 1], sys, par.Ts);
%       sw.states   % [1 1 1 1; 1 1 1 1; 0 1 0 1]: after [1 1 0], zero is applied as [1 1 1]

V    = dec2bin(0:7).' - '0';            % all eight switch states, one per column
Ns   = numel(u);
S    = zeros(3, Ns);
prev = zeros(3, 1);
nSw  = zeros(3, 1);
for k = 1:Ns
    s    = sys.modeInfo.sw(u(k), :).';
    D    = V - s;                       % same voltage when all phases differ by the same amount
    cand = V(:, all(D == D(1, :), 1));
    [~, i] = min(sum(abs(cand - prev), 1));
    s    = cand(:, i);
    nSw  = nSw + abs(s - prev);
    prev = s;
    S(:, k) = s;
end
sw.states   = S;
sw.nSw      = nSw;
sw.fswPhase = nSw/(2*Ns*Ts);
sw.fsw      = mean(sw.fswPhase);
sw.uInit    = zeros(3, 1);
end
