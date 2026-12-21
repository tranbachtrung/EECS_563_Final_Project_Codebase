# EECS 563 Final Project: Certified Bounds on the Optimal Average Cost of Switched Affine Systems

This code accompanies the report *Certified Lower Bounds on the Optimal Average Cost of Switched Affine Systems* (EECS 563 Final Project). It brackets the best achievable average cost $`\rho^*`$ of a switched affine system. A sum-of-squares (SOS) program gives a certified (guaranteed) lower bound, and a controller simulated in closed loop, such as a finite-control-set MPC (FCS-MPC), gives an empirical upper bound. Section numbers below refer to the report.

The code requires MATLAB (tested on R2026a) and [YALMIP](https://yalmip.github.io). MOSEK solves the semidefinite programs, and Gurobi solves the FCS-MPC problem. The Parallel Computing Toolbox is optional; when it is installed, the closed loops run in parallel.

## Quick Start

In MATLAB, from the folder of this README, run the three-phase inverter example of Sec. IV:

```matlab
setup_paths                                         % warns if YALMIP, MOSEK or Gurobi is missing
par = three_phase_rl_params();                      % quick test: d = 1..4, 2000 steps (~2 min)
% par = three_phase_rl_params('dList', 1:6, 'Nsim', 10000);   % settings of the report
R = three_phase_rl_experiment(par, fullfile(tempdir, 'quick_test'));
```

The results, `summary.txt` and the figures are written to the given folder. The
saved report results are in `examples/three_phase_rl/experiments/report/results/`.
To redraw the report figures from them without any solver:

```matlab
load(fullfile('examples', 'three_phase_rl', 'experiments', 'report', 'results', 'results.mat'));
make_figures(R, fullfile(tempdir, 'report_figures'))
```

## Problem

The system is switched affine (Sec. II),

```math
x_{k+1} = f_{u_k}(x_k) = A_{u_k} x_k + b_{u_k}, \qquad u_k \in \mathcal U := \mathbb N_{[1,m]},
```

and the mode may switch freely at every step. The state is confined to the basic
semialgebraic set

```math
\mathcal X := \{\, x \in \mathbb R^n : g_i(x) \ge 0,\ i \in \mathbb N_{[1,n_g]};\ \ q_j(x) = 0,\ j \in \mathbb N_{[1,n_q]} \,\}.
```

The stage cost $`\ell \in \mathbb R[x]`$ is non-negative on $`\mathcal X`$ and does
not depend on the mode. The set
$`\mathcal U(x) := \{u \in \mathcal U : f_u(x) \in \mathcal X\}`$ contains
the admissible modes at $`x`$, and $`\mathcal S(x)`$ contains the switching
sequences that keep the trajectory from $`x`$ in $`\mathcal X`$. The average cost
of a sequence $`s \in \mathcal S(x)`$, the average-cost value function, and the
best achievable average cost are

```math
J^{s}(x) := \limsup_{N\to\infty} \tfrac1N \textstyle\sum_{k=0}^{N-1} \ell(x_k), \qquad
J^*(x) := \inf_{s \in \mathcal S(x)} J^{s}(x), \qquad
\rho^* := \inf_{x \in \mathcal X} J^*(x).
```

The report makes two assumptions, which the code calls the compact-region and
the controlled-invariant assumptions. Assumption 1: $`\mathcal X`$ is compact and
basic semialgebraic, and $`\ell \ge 0`$ is redundantly included as $`g_1 = \ell`$.
Assumption 2: $`\mathcal S(x) \neq \emptyset`$ for every $`x \in \mathcal X`$,
i.e., $`\mathcal X`$ is controlled invariant.

## Lower Bound

Suppose that a bounded function $`h : \mathcal X \to \mathbb R`$ and a scalar
$`\underline\rho`$ satisfy (Sec. III-A)

```math
\delta_u(x; h, \underline\rho) := \ell(x) + h(A_u x + b_u) - h(x) - \underline\rho \ \ge\ 0
\qquad \forall x \in \mathcal X_u,\ \forall u \in \mathcal U,
\qquad \mathcal X_u := \mathcal X \cap f_u^{-1}(\mathcal X).
```

Then $`\underline\rho \le J^s(x)`$ for every $`x \in \mathcal X`$ and
$`s \in \mathcal S(x)`$, so $`\underline\rho \le \rho^*`$. The SOS program
(Sec. III-B) restricts $`h`$ to $`h(x) = c^\top v_{2d}(x) \in \mathbb R[x]_{2d}`$
with $`[c]_0 = 0`$, where $`d`$ is the relaxation order, and replaces
non-negativity on $`\mathcal X_u`$ by membership in the truncated quadratic
module:

```math
\rho^{(d)} := \max\ \underline\rho
\quad \text{s.t.} \quad
\delta_u(\cdot\,; h, \underline\rho) \in \mathcal Q_{2d}(\mathcal X_u) \quad \forall u \in \mathcal U,
```

```math
\mathcal Q_{2d}(\mathcal X_u) := \Big\{ s_{u,0} + \textstyle\sum_{i=1}^{2n_g} s_{u,i}\, g_{u,i} + \sum_{j=1}^{2n_q} p_{u,j}\, q_{u,j} \Big\}.
```

Here $`\{g_{u,i}\} = \{g_i, g_i \circ f_u\}`$ and $`\{q_{u,j}\} = \{q_j, q_j \circ f_u\}`$
describe $`\mathcal X_u`$, the $`s_{u,i}`$ are SOS polynomials, the $`p_{u,j}`$ are
free polynomials, and every product has degree at most $`2d`$. The maximization
is over $`\underline\rho`$, $`c`$ and the multipliers. This problem is a
semidefinite program (SDP), which `sos_one_step_lower_bound` builds and solves.
The order $`d`$ is admissible if $`2d \ge \max\{\deg \ell, \deg g_i, \deg q_j\}`$.
Because $`g_1 = \ell`$, the pair $`(h, \underline\rho) = (0, 0)`$ is feasible for
every admissible $`d`$. The solution gives the certified bound
$`\rho^{(d)} \le \rho^*`$, up to the solver tolerances, and the certificate
$`h^{(d)}`$.

## Upper Bound

Any admissible controller gives an empirical upper bound. If its switching
sequence $`s`$ keeps the trajectory from $`x_0`$ in $`\mathcal X`$, then
$`\rho^* \le J^*(x_0) \le J^s(x_0)`$. The FCS-MPC `fcs_mpc` solves at every
time $`k`$ (Sec. IV-D)

```math
\begin{aligned}
\min_{\{u(j|k)\}_{j=0}^{N_{\mathrm{mpc}}-1}} \quad & J(k) = \tfrac{1}{N_{\mathrm{mpc}}+1} \textstyle\sum_{j=0}^{N_{\mathrm{mpc}}} \ell(x(j|k)) \\
\text{s.t.} \quad & x(j+1|k) = A_{u(j|k)}\, x(j|k) + b_{u(j|k)}, \quad u(j|k) \in \mathcal U, \quad j \in \mathbb N_{[0,N_{\mathrm{mpc}}-1]}, \\
& g_i(x(j|k)) \ge 0, \quad i \in \mathbb N_{[1,n_g]}, \quad j \in \mathbb N_{[0,N_{\mathrm{mpc}}]}, \\
& x(0|k) = x_k,
\end{aligned}
```

and applies $`u_k = u(0|k)`$. The equalities $`q_j = 0`$ are left out because they
are invariants of the dynamics. `simulate_closed_loop` runs a controller for
$`N_{\mathrm{sim}}`$ steps and returns the empirical average cost
$`\bar J = \tfrac{1}{N_{\mathrm{sim}}} \sum_{k=0}^{N_{\mathrm{sim}}-1} \ell(x_k)`$,
an estimate of $`J^s(x_0)`$.

A simpler controller is the switching law `switching_law`, which needs no
optimization solver. For a function $`V : \mathbb R^n \to \mathbb R`$, it
evaluates $`V`$ at the $`m`$ candidate next states and applies

```math
u_k \in \arg\min_{u \in \mathcal U(x_k)} V(f_u(x_k)).
```

With the certificate $`V = h^{(d)}`$, this is the certificate-based switching
law of Sec. III-C: since $`\ell`$ does not depend on $`u`$, it is the minimizer of
the average-cost optimality equation with the relative value function replaced
by $`h^{(d)}`$. Unlike $`\rho^{(d)}`$, its closed-loop average cost carries no
guarantee; like that of any other controller, it is an empirical upper bound.

## Interface

The tools take the problem data first, in the order `(sys, X, ell, ...)`, and
leave out what they do not use:

```matlab
sys.n, sys.m, sys.A{u}, sys.b{u}   % x_{k+1} = A_u x_k + b_u, with u = 1..m
sys.scale                          % optional: the typical size of each state, n x 1
X.g = {@(x) ...};  X.q = {@(x) ...};
X.sample = @(Ns) ...               % returns Ns points of X as columns
ell = @(x) ...                     % the stage cost, non-negative on X
```

Every polynomial is written column-wise, for example
`@(x) x(1,:).^2 + x(2,:).^2`, so that the same handle works on a YALMIP `sdpvar`
and on an $`n \times N`$ array of points.

A typical session looks like this:

```matlab
setup_paths
rc   = check_region(sys, X, ell);                         % checks the two assumptions
out  = sos_one_step_lower_bound(sys, X, ell, d);          % out.rho is rho^(d), out.h is h^(d)
S    = one_step_sdp_size(sys, X, ell, 1:6);               % optional: the SDP sizes for each d
ctrl = fcs_mpc(sys, Xmpc, ell, Nmpc);                     % Xmpc: X without ell in X.g; ctrl.input(x) returns the mode
ctrl = switching_law(sys, X, out.h);                      % the switching law with V = h^(d)
res  = simulate_closed_loop(sys, ell, ctrl, x0, Nsim);    % res.Jbar is the average cost
```

Each function has a help block that lists its inputs and outputs and gives an
example.

`sos_one_step_lower_bound`, `fcs_mpc` and `switching_law` pass every region
they receive to `check_region`, and the run stops if a check fails. The checks
can be switched off with `opts.checkRegion = false`.

| check | method |
|---|---|
| compact (Assumption 1) | A small SOS program certifies $`R^2 - \lVert x\rVert^2 \in \mathcal Q_{2d}(\mathcal X)`$, which proves $`\lVert x\rVert \le R`$ on $`\mathcal X`$, and reports the smallest $`R`$. If no certificate exists, the constraint $`R^2 - \lVert x\rVert^2 \ge 0`$ should be added to `X.g`. |
| controlled invariant (Assumption 2) | `check_controlled_invariant_sampled` requires that some mode keeps each sample in $`\mathcal X`$. A pass is evidence, not a proof. |
| $`\ell \ge 0`$, $`\ell \in \{g_i\}`$ | The cost is evaluated on the samples. A missing $`\ell`$ only triggers a warning: any bound returned stays valid, but the SDP may be infeasible at some orders $`d`$. |
| sampler | Every point from `X.sample` must satisfy $`g_i \ge 0`$ and $`q_j = 0`$. |

## Layout

```
setup_paths.m
common/                       check_region, check_problem, normalize_problem, compose_matrix
one_step_lower_bound/         sos_one_step_lower_bound, one_step_sdp_size
fcs_mpc/                      fcs_mpc, fcs_mpc_gurobi, fcs_mpc_enumerate
switching_law/                switching_law
closed_loop/                  simulate_closed_loop
check_controlled_invariant/   check_controlled_invariant_sampled
examples/<example>/
  <example>_system.m  <example>_region.m  <example>_params.m  <example>_experiment.m
  experiments/<experiment>/
    run_<experiment>.m  results/  figures/
```

The top-level folders hold the general tools. In an example folder, the
`_system` file defines the dynamics and the cost, the `_region` file defines
$`\mathcal X`$, the `_params` file holds the settings, and the `_experiment`
function runs the whole pipeline for one set of settings. Each experiment
folder contains its run script, and the run writes its results and figures
next to the script. Another experiment is a copy of an existing folder with a
different settings line. The example of the report is
`examples/three_phase_rl`, and its results are in
`examples/three_phase_rl/experiments/report`.

## Numerical Notes

`normalize_problem` implements the scaling of Sec. III-B-3. It substitutes
$`x = S\tilde x`$ with $`S = \mathrm{diag}(s)`$, where $`s`$ is `sys.scale`, and
divides each of $`\ell(S\tilde x)`$, $`g_i(S\tilde x)`$ and $`q_j(S\tilde x)`$ by its
largest absolute coefficient. The constraints keep their signs and zeros, and
the cost is multiplied by $`\kappa > 0`$. The SOS and MPC functions call it
themselves. The results in the original units are
$`\rho^{(d)} = \tilde\rho^{(d)}/\kappa`$ and
$`h^{(d)}(x) = \tilde h^{(d)}(S^{-1}x)/\kappa`$.

`compose_matrix` computes the matrix $`T`$ with $`v(Ax+b) = T\,v(x)`$, in
`monpowers` order. YALMIP's `recovermonoms` must not be used for this, because
it returns wrong monomials for an affine argument.

Multipliers of degree 0 are plain scalars, and the SOS ones are constrained to
be non-negative.

`sos_one_step_lower_bound` returns three measures of accuracy. The `solvesos`
residual is given as `sosres` and as `sosresRel`, which is relative to
$`\tilde\rho^{(d)}`$. The value `minres` is the smallest $`\delta_u`$ over
20000 samples of $`\mathcal X_u`$, and it should be non-negative. MOSEK's primal
and dual violations are given as `pinf` and `dinf`; they are only available
when `opts.verbose = 1`.

The default `'gurobi'` backend of `fcs_mpc` solves a mixed-integer program with
one binary per mode and step. It needs some coordinates whose update does not
depend on the mode, and it finds them itself. Gurobi runs with
`MIPGap = 1e-9`, `MIPGapAbs = 1e-11` and `Threads = 1`. The `'enumerate'`
backend tries all $`m^{N_{\mathrm{mpc}}}`$ mode sequences. If no sequence keeps
the horizon feasible, the state constraints are dropped for that step and
`info.relaxed` is set. Under `parfor`, the controller must be built inside the
loop body.
