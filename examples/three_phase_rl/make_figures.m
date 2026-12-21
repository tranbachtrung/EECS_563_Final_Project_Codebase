function make_figures(R, outdir)
%MAKE_FIGURES  Draw the figures of one experiment and save them as PDF, PNG and FIG.
%
%   MAKE_FIGURES(R)          saves the figures in R.outDir/figures
%   MAKE_FIGURES(R, outdir)  saves them in outdir
%
%   It only plots what is already in R, so the look can be changed and the
%   figures redrawn without rerunning anything:
%       load(fullfile('experiments', 'report', 'results', 'results.mat'));  make_figures(R)
%   The FIG files are editable MATLAB figures; open them with openfig.
%
%   Everything is shown as THD = sqrt(average cost), in percent.
%     hierarchy  THD against the relaxation order d. Blue markers are the
%                certified bounds sqrt(rho^(d)), the purple dashed line is the
%                analytic baseline sqrt(nu), and each orange line is one
%                closed loop of the FCS-MPC. Every run is drawn rather than a
%                mean, because different runs settle into different limit
%                cycles. Dark green lines are the runs of the switching law
%                with V = h^(d) for the largest d, if it was run. No switching
%                law can reach the shaded blue area below the best bound.
%     sweep      the running THD of every closed loop against the time step
%                (log scale), FCS-MPC in orange and the switching law in dark
%                green, with the bounds as dotted blue lines, the baseline
%                dashed, and the same shaded area.
%     traces     one representative closed loop over the last fundamental
%                period, drawn like a scope: the phase currents i^a, i^b, i^c
%                with their sinusoidal references on top, and the switch
%                positions of each phase below. Each phase keeps its color;
%                the FCS-MPC is solid and the switching law dashed, and both
%                start from the same initial condition. The run is the one
%                closest to the middle of both THD rankings, so it shows
%                typical behavior rather than the best or worst case.
%                S.traceRun below selects another run.
%     dq_plane   the same two runs in the (i^d, i^q) plane, one panel per
%                controller side by side with the same limits and equal
%                scaling, each with the reference i_ref (+) and the boundary
%                of the region X (gray). The panel titles name the controllers.
%
%   Input    R with fields d, thd (sqrt(rho) as a fraction), nu, mpcTHD,
%            mpc(i).Jrun and par.N, plus an optional output folder. The
%            switching law is drawn when R has hLaw(i).Jrun, hLawTHD and hLawD.
%            The traces use mpc(i).x and mpc(i).sw.states (and the same
%            fields of hLaw). Without closed loops (no R.mpc), the hierarchy
%            figure shows only the bounds and the others are skipped.
%   Output   none; the files are written to disk
%
%   Example (from examples/three_phase_rl)
%       load(fullfile('experiments', 'report', 'results', 'results.mat'));  make_figures(R, tempdir)

if nargin < 2 || isempty(outdir)
    outdir = fullfile(R.outDir, 'figures');
end
if ~exist(outdir, 'dir'), mkdir(outdir); end

% Look and feel.
S.FS      = 10;                  % base font size [pt]
S.W       = 3.5;                 % figure width  [in] (one IEEE column)
S.H       = 2.35;                % figure height [in]
S.cLB     = [0.00 0.35 0.70];    % certified SOS bound (blue)
S.cBase   = [0.55 0.10 0.60];    % analytic baseline   (purple)
S.cMPC    = [0.85 0.33 0.10];    % FCS-MPC             (orange)
S.cH      = [0.00 0.39 0.00];    % switching law       (dark green)
S.aShade  = 0.09;                % opacity of the shaded "unreachable" area
S.aMPC1   = 0.55;                % opacity of the run lines in the hierarchy figure
S.aMPC2   = 0.45;                % opacity of the run curves in the sweep figure
S.aLabelH = 0.5;                 % opacity of the box behind the switching-law label in the sweep figure
S.aLabelM = 0.85;                % same for the FCS-MPC label, which can cross the bound lines
S.lwBound = 1.3;                 % sqrt(rho^(d)) curve
S.lwBase  = 1.1;                 % baseline
S.lwRun   = 0.5;                 % closed-loop curves in the sweep figure
S.mkSize  = 4;                   % marker size in the hierarchy figure
S.yl1     = [0 7.5];             % y-range of the hierarchy figure [%] (raised if the data need more)
S.yTop2   = 1.45;                % top of the sweep figure, relative to the highest final value
S.xPad1   = 0.45;                % space left and right of the first and last d
S.logX2   = true;                % log time axis in the sweep figure
S.annot   = true;                % the text labels on the plots
S.Wtr     = 7.16;                % width of the traces figure [in] (both IEEE columns)
S.Htr     = 4.6;                 % height of the traces figure [in]
S.Hdq     = 2.0;                 % height of the dq-plane figure [in] (width S.W)
S.lwDq    = 0.3;                 % line width in the dq-plane figure (solid for both controllers)
S.cPh     = [0.00 0.45 0.74;     % phase a (blue)
             0.85 0.33 0.10;     % phase b (red-orange)
             0.93 0.69 0.13];    % phase c (yellow)
S.cRef    = [0.35 0.35 0.35];    % sinusoidal references (gray)
S.lsMPC   = '-';                 % FCS-MPC traces
S.lsH     = '--';                % switching law traces
S.lwTr    = 0.8;                 % line width of the traces
S.traceRun = [];                 % run shown in traces and dq_plane ([] picks a typical one)

% The default font sizes are changed for this call and restored afterwards.
fs0 = get(groot, {'defaultAxesFontSize', 'defaultTextFontSize'});
set(groot, 'defaultAxesFontSize', S.FS, 'defaultTextFontSize', S.FS);
restore = onCleanup(@() set(groot, 'defaultAxesFontSize', fs0{1}, 'defaultTextFontSize', fs0{2}));

d      = R.d(:).';
thdSOS = 100*R.thd(:).';
thdNu  = 100*sqrt(R.nu);
best   = max(thdSOS);
hasMPC = isfield(R, 'mpc') && ~isempty(R.mpc);
thdMPC = [];  if hasMPC, thdMPC = 100*R.mpcTHD(:).'; end
hasH   = isfield(R, 'hLaw') && ~isempty(R.hLaw);
thdH   = [];  dH = [];
if hasH, thdH = 100*R.hLawTHD(:).';  dH = R.hLawD; end

% The hierarchy figure: the bounds against the relaxation order.
[f1, ax] = new_axes(S, false);
xl = [min(d) - S.xPad1, max(d) + S.xPad1];
yl = [0, max(S.yl1(2), 1.15*max([thdSOS thdMPC thdH]))];   % S.yl1, unless the data need more
shade(ax, xl, [0 best], S.cLB, S.aShade);
if hasMPC, plot(ax, xl, [thdMPC; thdMPC], '-', 'Color', [S.cMPC S.aMPC1], 'LineWidth', 0.7); end
if hasH,   plot(ax, xl, [thdH; thdH],     '-', 'Color', [S.cH S.aMPC1],   'LineWidth', 0.7); end
plot(ax, xl, [thdNu thdNu], '--', 'Color', S.cBase, 'LineWidth', S.lwBase);
plot(ax, d, thdSOS, '-o', 'Color', S.cLB, 'MarkerFaceColor', S.cLB, ...
     'LineWidth', S.lwBound, 'MarkerSize', S.mkSize);
for i = 1:numel(d)
    text(ax, d(i), thdSOS(i) - 0.035*diff(yl), sprintf('%.2f', thdSOS(i)), ...
         'Horiz', 'center', 'Vert', 'top', 'FontSize', S.FS - 2, 'Color', S.cLB);
end
xlabel(ax, 'relaxation order $d$', 'Interpreter', 'latex');
ylabel(ax, 'THD [\%]', 'Interpreter', 'latex');
xlim(ax, xl);  ylim(ax, yl);  xticks(ax, d);
% Both run labels go just above their bands. The FCS-MPC label drops below its
% band, at the left edge where the bound curve is lowest, if the
% switching-law band leaves no room above it.
if S.annot
    labels = no_labels();
    if hasMPC
        ceilingMPC = yl(2);  if hasH, ceilingMPC = min(thdH); end
        labels(end+1) = run_label(mpc_text(R.par.N, thdMPC), S.cMPC, mean(xl), 'center', ...
                                  [min(thdMPC) max(thdMPC)], 'above', ceilingMPC, 0);
    end
    if hasH
        labels(end+1) = run_label(h_text(dH, thdH), S.cH, mean(xl), 'center', ...
                                  [min(thdH) max(thdH)], 'above', yl(2), 0);
    end
    annotate(ax, S, xl, yl, labels, thdNu);
end
save_fig(f1, outdir, 'hierarchy');

% The sweep figure: the running THD over time. This and the next figures
% need closed loops.
if ~hasMPC
    fprintf('figures written to %s (no closed loops, so only the hierarchy figure)\n', outdir);
    return
end
[f2, ax] = new_axes(S, S.logX2);
TH = running_thd(R.mpc);
k  = 1:size(TH, 2);
xl = [k(1) k(end)];
TH2 = [];
if hasH, TH2 = running_thd(R.hLaw); end
fin = TH(:, end);  if hasH, fin = [fin; TH2(:, end)]; end
yl = [0, S.yTop2*max([max(fin) best])];   % the first few steps may go off the top; that is fine
shade(ax, xl, [0 best], S.cLB, S.aShade);
plot(ax, k, TH, '-', 'Color', [S.cMPC S.aMPC2], 'LineWidth', S.lwRun);
if hasH, plot(ax, k, TH2, '-', 'Color', [S.cH S.aMPC2], 'LineWidth', S.lwRun); end
for i = 1:numel(d)
    plot(ax, xl, thdSOS(i)*[1 1], ':', 'Color', S.cLB, 'LineWidth', 0.8);
end
plot(ax, xl, thdNu*[1 1], '--', 'Color', S.cBase, 'LineWidth', S.lwBase);
xlabel(ax, 'time step $k$', 'Interpreter', 'latex');
ylabel(ax, 'running THD [\%]', 'Interpreter', 'latex');
xlim(ax, xl);  ylim(ax, yl);
% The run labels sit flush with the right edge, the FCS-MPC label just below
% where its runs end and the switching-law label just above where its runs end.
% They cross the transients, so they get a light box. When the bracket is
% tight, the FCS-MPC label also crosses the bound lines, so its box is denser.
if S.annot
    labels = no_labels();
    labels(end+1) = run_label(mpc_text(R.par.N, thdMPC), S.cMPC, xl(2), 'right', ...
                              [min(TH(:, end)) max(TH(:, end))], 'below', yl(2), S.aLabelM);
    if hasH
        labels(end+1) = run_label(h_text(dH, thdH), S.cH, xl(2), 'right', ...
                                  [min(TH2(:, end)) max(TH2(:, end))], 'above', yl(2), S.aLabelH);
    end
    annotate(ax, S, xl, yl, labels, thdNu);
end
save_fig(f2, outdir, 'sweep');

% The traces and dq_plane figures: one typical run over the last fundamental
% period.
i0 = pick_run(R, S.traceRun, hasH);
T  = last_period(R, i0, hasH);
fprintf('traces: run %d of %d (FCS-MPC THD %.2f %%', i0, numel(R.mpc), 100*R.mpcTHD(i0));
if hasH, fprintf(', h law THD %.2f %%', 100*R.hLawTHD(i0)); end
fprintf(')\n');
draw_traces(S, T, outdir);
draw_dq_plane(S, R, T, outdir);

fprintf('figures written to %s\n', outdir);
end

% =========================================================================
function [f, ax] = new_axes(S, logX)
f  = figure('Units', 'inches', 'Position', [1 1 S.W S.H], 'Color', 'w');
ax = axes(f);
style_axes(ax, logX);
end

function style_axes(ax, logX)
hold(ax, 'on');  box(ax, 'on');  grid(ax, 'on');
ax.GridAlpha            = 0.12;
ax.Layer                = 'top';       % draw the grid on top of the shading
ax.TickLabelInterpreter = 'latex';
ax.Toolbar.Visible      = 'off';       % stops exportgraphics from warning
if ~isa(ax.Parent, 'matlab.graphics.layout.TiledChartLayout')
    ax.PositionConstraint = 'outerposition';   % a tiled layout places its axes itself
end
if logX, ax.XScale = 'log'; end
end

function TH = running_thd(runs)
% The running THD in percent, one row per closed loop.
TH = zeros(numel(runs), numel(runs(1).Jrun));
for i = 1:numel(runs)
    TH(i, :) = 100*sqrt(runs(i).Jrun(:).');
end
end

function i0 = pick_run(R, i0, hasH)
% The run closest to the middle of the THD ranking of the FCS-MPC and, if it
% was run, of the switching law. Ranks are used rather than values, so that a
% few runs that settled into a worse limit cycle do not pull the choice.
if ~isempty(i0), return; end
n   = numel(R.mpcTHD);
dev = abs(ranks(R.mpcTHD) - (n + 1)/2);
if hasH, dev = dev + abs(ranks(R.hLawTHD) - (n + 1)/2); end
[~, i0] = min(dev);
end

function r = ranks(v)
[~, p] = sort(v(:));
r = zeros(numel(v), 1);
r(p) = 1:numel(v);
end

function T = last_period(R, i0, hasH)
% Run i0 of each controller over the last fundamental period: time, dq and
% abc currents, and switch positions. Step k applies sw.states(:, k) from
% time (k-1)*Ts to k*Ts, so the window holds P steps and P+1 states.
par = R.par;
[~, ~, ex] = three_phase_rl_system(par);
Ns  = numel(R.mpc(i0).u);
P   = min(Ns, round(1/(par.fe*par.Ts)));   % steps per fundamental period
k   = Ns - P + 1 : Ns + 1;                 % columns of x in the window
T.t = 1e3*par.Ts*(k - 1);                  % time [ms]

src  = {R.mpc(i0)};
name = {sprintf('FCS-MPC, $N=%d$', par.N)};
tick = {'MPC'};
thd  = R.mpcTHD(i0);
if hasH
    src{2}  = R.hLaw(i0);
    name{2} = sprintf('$\\arg\\min\\nolimits_u h^{(%d)}(f_u(x))$', R.hLawD);
    tick{2} = sprintf('$h^{(%d)}$', R.hLawD);
    thd(2)  = R.hLawTHD(i0);
end
for j = 1:numel(src)
    [xi, th] = ex.fromState(src{j}.x(:, k));
    idq = xi + par.iref;
    T.c(j).idq  = idq;
    T.c(j).iabc = dq_to_abc(ex, idq, th);
    T.c(j).u    = src{j}.sw.states(:, k(1:end-1));
    T.c(j).name = name{j};
    T.c(j).tick = tick{j};
    T.c(j).thd  = thd(j);
end
% The angle does not depend on the modes, so both runs share it.
T.iabcRef = dq_to_abc(ex, repmat(par.iref, 1, numel(k)), th);
end

function iabc = dq_to_abc(ex, idq, th)
% Back from dq to abc for balanced currents. Gamma*Gamma' = 2/3*I, so
% i_abc = 3/2*Gamma(theta)'*i_dq.
iabc = zeros(3, numel(th));
for k = 1:numel(th)
    iabc(:, k) = 1.5*ex.gamma(th(k)).'*idq(:, k);
end
end

function draw_traces(S, T, outdir)
% Phase currents on top, switch positions of each phase below. In each
% switch strip the FCS-MPC occupies the band [0, 1] and the switching law the
% band [-1.5, -0.5], so that the two do not hide each other.
f  = figure('Units', 'inches', 'Position', [1 1 S.Wtr S.Htr], 'Color', 'w');
tl = tiledlayout(f, 11, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
ls = {S.lsMPC, S.lsH};
nc = numel(T.c);
ph = 'abc';

axs = nexttile(tl, 1, [5 1]);
ax  = axs;  style_axes(ax, false);
plot(ax, T.t, T.iabcRef, '-', 'Color', S.cRef, 'LineWidth', 0.5);
for j = 1:nc
    for p = 1:3
        plot(ax, T.t, T.c(j).iabc(p, :), ls{j}, 'Color', S.cPh(p, :), 'LineWidth', S.lwTr);
    end
end
% The legend, at the bottom, uses stand-in lines: color names the phase, style
% the controller.
h = gobjects(0);
for p = 1:3
    h(end+1) = plot(ax, NaN, NaN, '-', 'Color', S.cPh(p, :), 'LineWidth', 1.5, ...
                    'DisplayName', sprintf('$i^%s$', ph(p))); %#ok<AGROW>
end
h(end+1) = plot(ax, NaN, NaN, '-', 'Color', S.cRef, 'LineWidth', 0.5, 'DisplayName', 'reference');
for j = 1:nc
    h(end+1) = plot(ax, NaN, NaN, ls{j}, 'Color', 'k', 'LineWidth', S.lwTr, 'DisplayName', ...
                    sprintf('%s (THD $%.2f$\\%%)', T.c(j).name, 100*T.c(j).thd)); %#ok<AGROW>
end
lg = legend(ax, h, 'Interpreter', 'latex', 'Orientation', 'horizontal', 'NumColumns', numel(h), ...
            'Box', 'off', 'FontSize', S.FS - 1.5, 'AutoUpdate', 'off');
lg.Layout.Tile = 'south';
yMax = 1.08*max(abs([T.iabcRef(:); reshape([T.c.iabc], [], 1)]));
ylim(ax, [-yMax yMax]);
ylabel(ax, '$i$ [A]', 'Interpreter', 'latex');
ax.XTickLabel = [];

off = [0, -1.5];
for p = 1:3
    ax = nexttile(tl, 4 + 2*p, [2 1]);  style_axes(ax, false);
    axs(end+1) = ax; %#ok<AGROW>
    for j = 1:nc
        u = T.c(j).u(p, :);
        stairs(ax, T.t, [u u(end)] + off(j), ls{j}, 'Color', S.cPh(p, :), 'LineWidth', S.lwTr);
    end
    yticks(ax, fliplr(off(1:nc)) + 0.5);
    yticklabels(ax, fliplr({T.c.tick}));
    ylim(ax, [min(off(1:nc)) - 0.25, 1.25]);
    ylabel(ax, sprintf('$u^%s$', ph(p)), 'Interpreter', 'latex');
    if p < 3, ax.XTickLabel = []; end
end
xlabel(ax, 'time [ms]', 'Interpreter', 'latex');
linkaxes(axs, 'x');
xlim(ax, T.t([1 end]));
save_fig(f, outdir, 'traces');
end

function draw_dq_plane(S, R, T, outdir)
% The same runs in the (i^d, i^q) plane, one panel per controller with the
% same limits and equal scaling, both drawn with thin solid lines. Gray is the
% boundary of X, + the reference.
f  = figure('Units', 'inches', 'Position', [1 1 S.W S.Hdq], 'Color', 'w');
tl = tiledlayout(f, 1, numel(T.c), 'TileSpacing', 'compact', 'Padding', 'compact');
cC = {S.cMPC, S.cH};
iref = R.par.iref;
B  = region_boundary(R.region);
for j = 1:numel(T.c)
    ax = nexttile(tl);  style_axes(ax, false);
    if ~isempty(B)
        plot(ax, iref(1) + B(1, :), iref(2) + B(2, :), '-', 'Color', S.cRef, 'LineWidth', 0.6);
        r = 1.06*max(abs(B), [], 2);       % frame the region tightly
        xlim(ax, iref(1) + [-r(1) r(1)]);
        ylim(ax, iref(2) + [-r(2) r(2)]);
    end
    plot(ax, T.c(j).idq(1, :), T.c(j).idq(2, :), '-', 'Color', cC{j}, 'LineWidth', S.lwDq);
    plot(ax, iref(1), iref(2), 'k+', 'MarkerSize', 7, 'LineWidth', 1);
    daspect(ax, [1 1 1]);
    title(ax, T.c(j).name, 'Interpreter', 'latex', 'FontWeight', 'normal', 'FontSize', S.FS - 1);
    xlabel(ax, '$i^d$ [A]', 'Interpreter', 'latex');
    if j == 1, ylabel(ax, '$i^q$ [A]', 'Interpreter', 'latex'); else, ax.YTickLabel = []; end
end
save_fig(f, outdir, 'dq_plane');
end

function B = region_boundary(spec)
% Points on the boundary of the region in the xi plane, as in
% three_phase_rl_region ([] for a region type it does not know).
a = linspace(0, 2*pi, 361);
switch lower(spec.type)
    case 'disk',    B = spec.Dxi*[cos(a); sin(a)];
    case 'ellipse', B = sqrtm(inv(spec.P))*[cos(a); sin(a)];
    otherwise,      B = [];
end
end

function annotate(ax, S, xl, yl, labels, thdNu)
% Put the run labels (see run_label), the baseline label and the note on the
% axes. A run label goes just above or just below its band, as its side says;
% one that would reach above its ceiling goes just below its band instead,
% left-aligned at the left edge of the axes.
% A run label with a positive boxAlpha gets a white box of that opacity.
% The baseline label sits on the baseline (the descent of the text keeps it
% clear of the line) and the two-line note just above the x axis, both
% centered. Text extents are read in data units, so the axis limits must be
% final before this is called.
pad  = 0.01*diff(yl);
xMid  = mean(xl);
xLeft = xl(1) + 0.02*diff(xl);
if strcmp(ax.XScale, 'log')                     % the middle and left edge of a log axis
    xMid  = sqrt(xl(1)*xl(2));
    xLeft = xl(1)*(xl(2)/xl(1))^0.02;
end
for i = 1:numel(labels)
    L = labels(i);
    t = text(ax, L.x, L.band(2) + pad, L.str, 'Horiz', L.ha, 'Vert', 'bottom', ...
             'FontSize', S.FS - 1.5, 'Color', L.color, 'Interpreter', 'latex');
    drawnow                                     % so that Extent reflects the final layout
    e = t.Extent;                               % [left bottom width height] in data units
    if strcmp(L.side, 'above') && e(2) + e(4) > L.ceiling
        t.Position(1:2) = [xLeft, L.band(1) - pad];
        t.HorizontalAlignment = 'left';
        t.VerticalAlignment = 'top';
    elseif strcmp(L.side, 'below')
        t.Position(2) = L.band(1) - pad;
        t.VerticalAlignment = 'top';
    end
    if L.boxAlpha > 0, box_behind(ax, t, L.boxAlpha); end
end
text(ax, xMid, thdNu, sprintf('analytic baseline: $%.2f$\\%%', thdNu), ...
     'Horiz', 'center', 'Vert', 'bottom', 'FontSize', S.FS - 1.5, 'Color', S.cBase, 'Interpreter', 'latex');
note = {'there exists no admissible control law', 'that can achieve THD in the blue region'};
text(ax, xMid, pad, note, 'Horiz', 'center', 'Vert', 'bottom', ...
     'FontSize', S.FS - 1.5, 'Color', 0.75*S.cLB, 'Interpreter', 'latex');
end

function box_behind(ax, t, alpha)
% A white box with opacity alpha behind the text t.
drawnow
e  = t.Extent;
bx = e(1) + [0 e(3)];
by = e(2) + [0 e(4)];
patch(ax, bx([1 2 2 1]), by([1 1 2 2]), 'w', 'FaceAlpha', alpha, ...
      'EdgeColor', 'none', 'HandleVisibility', 'off');
uistack(t, 'top');
end

function L = run_label(str, color, x, ha, band, side, ceiling, boxAlpha)
% One run label for annotate: text str in the given color at x with
% horizontal alignment ha, for the lines that span band = [lowest highest],
% on side 'above' or 'below' them, never reaching above ceiling, with a white
% box of opacity boxAlpha behind it (0 for none).
L = struct('str', str, 'color', color, 'x', x, 'ha', ha, 'band', band, ...
           'side', side, 'ceiling', ceiling, 'boxAlpha', boxAlpha);
end

function L = no_labels()
% An empty list of run labels.
L = struct('str', {}, 'color', {}, 'x', {}, 'ha', {}, 'band', {}, 'side', {}, 'ceiling', {}, ...
           'boxAlpha', {});
end

function str = mpc_text(N, thd)
str = sprintf('FCS-MPC, $N=%d$: $%.2f$--$%.2f$\\%%', N, min(thd), max(thd));
end

function str = h_text(dH, thd)
str = sprintf('$\\arg\\min\\nolimits_u h^{(%d)}(f_u(x))$: $%.2f$--$%.2f$\\%%', dH, min(thd), max(thd));
end

function shade(ax, xl, yl, col, al)
patch(ax, [xl fliplr(xl)], [yl(1) yl(1) yl(2) yl(2)], col, ...
      'FaceAlpha', al, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end

function save_fig(f, outdir, name)
exportgraphics(f, fullfile(outdir, [name '.pdf']), 'ContentType', 'vector');
exportgraphics(f, fullfile(outdir, [name '.png']), 'Resolution', 400);
savefig(f, fullfile(outdir, [name '.fig']));   % editable copy: openfig(...)
end
