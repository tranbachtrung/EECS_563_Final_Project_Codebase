function par = three_phase_rl_params(varargin)
%THREE_PHASE_RL_PARAMS  Circuit values and run settings of the inverter example.
%
%   par = THREE_PHASE_RL_PARAMS()                          % the defaults below
%   par = THREE_PHASE_RL_PARAMS('Nsim', 20000, 'dList', 1:6)  % change any field
%
%   Name/value pairs override fields. The derived quantities at the end are
%   computed after the overrides, so they stay consistent with them.
%
%   Fields
%     circuit      r [Ohm], L [H], Vbus [V], fe [Hz], Ts [s], iref [A] (dq frame)
%     region       the region X, as a struct read by three_phase_rl_region.
%                  The default is the disk struct('type', 'disk', 'Dxi', 1.3);
%                  an ellipse is struct('type', 'ellipse', 'P', P).
%     SOS bound    dList (the orders d to solve), sdpSolver, verboseSDP (1 shows
%                  the MOSEK log, from which its violations are also read)
%     MPC          N (horizon) and mpcBackend ('gurobi' or 'enumerate')
%     switching    hLaw (true: also run the switching law with V = h^(d) for
%                  the largest d, see switching_law)
%     closed loop  Nsim (steps per run), nIC (number of initial conditions),
%                  seed (the initial conditions are drawn uniformly from the
%                  region with this seed), parallel (use parfor), nWorkers
%                  ([] for the default pool), verboseMPC (0 quiet, 1 one line
%                  per run, 2 also progress lines), printEvery.
%                  With nIC = 0, only the bounds are computed.
%     Aguilera     Q, R, P, K: the FCS-MPC design of [Aguilera 2015], which
%                  renders the disk Dxi = 1.3 invariant. Recorded for
%                  reference; the code does not use it.
%     derived      w = 2*pi*fe, Ac, Ad = I + Ts*Ac, M (rotation by w*Ts),
%                  bxi = Ts*Ac*iref, kv = Ts*Vbus/L, normI2 = ||iref||^2
%
%   The defaults are meant for quick runs, with d = 1..4 and 2000 closed-loop
%   steps. Orders up to 6 and 20000 steps are set with
%       par = three_phase_rl_params('dList', 1:6, 'Nsim', 20000);
%
%   Example
%       par = three_phase_rl_params('dList', 1:3);
%       par = three_phase_rl_params('region', struct('type', 'disk', 'Dxi', 1.5));

% Circuit.
par.r     = 5;          % phase resistance         [Ohm]
par.L     = 17e-3;      % phase inductance         [H]
par.Vbus  = 200;        % DC-link voltage          [V]
par.fe    = 50;         % electrical frequency     [Hz]
par.Ts    = 1e-4;       % sampling period          [s]
par.iref  = [5; 0];     % reference current, dq    [A]

% Region of interest X (see three_phase_rl_region).
par.region = struct('type', 'disk', 'Dxi', 1.3);

% SOS lower bounds.
par.dList      = 1:4;   % d = 5 and 6 take minutes each
par.sdpSolver  = 'mosek';
par.verboseSDP = 1;

% FCS-MPC.
par.N          = 5;
par.mpcBackend = 'gurobi';

% Switching law with V = h^(d) for the largest d.
par.hLaw       = true;

% Closed-loop runs.
par.Nsim       = 2000;  % 0.2 s, or 10 electrical periods
par.nIC        = 30;
par.seed       = 1;
par.parallel   = true;
par.nWorkers   = [];
par.verboseMPC = 1;
par.printEvery = 2000;

% MPC design from [Aguilera 2015]; not used by this code.
par.Q = eye(2);  par.R = 2*eye(2);  par.P = 1.746*eye(2);
par.K = [-0.4514 -0.0146; 0.0146 -0.4514];

% Apply the overrides.
if mod(numel(varargin), 2) ~= 0
    error('three_phase_rl_params:args', 'Give name/value pairs.');
end
for k = 1:2:numel(varargin)
    if ~isfield(par, varargin{k})
        error('three_phase_rl_params:field', 'Unknown field ''%s''.', varargin{k});
    end
    par.(varargin{k}) = varargin{k+1};
end

% Derived quantities.
par.w      = 2*pi*par.fe;
par.Ac     = [-par.r/par.L, par.w; -par.w, -par.r/par.L];
par.Ad     = eye(2) + par.Ts*par.Ac;
par.M      = [cos(par.w*par.Ts), -sin(par.w*par.Ts);
              sin(par.w*par.Ts),  cos(par.w*par.Ts)];
par.bxi    = par.Ts*par.Ac*par.iref;
par.kv     = par.Ts*par.Vbus/par.L;
par.normI2 = par.iref.'*par.iref;
end
