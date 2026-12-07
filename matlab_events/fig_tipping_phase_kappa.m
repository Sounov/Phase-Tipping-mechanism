function fig_tipping_phase_kappa(quick, ells)
%FIG_TIPPING_PHASE_KAPPA  The sensitive (tipping) phases in the (kappa, theta)
%                         plane, at fixed rotation rate omega, one panel per
%                         lobe number ell.
%
%   fig_tipping_phase_kappa            ell = 2 and 3, full resolution, ~4 min
%   fig_tipping_phase_kappa(true)      the same, coarse preview,        ~40 s
%   fig_tipping_phase_kappa(true, 1)   a single panel at ell = 1
%
%   Companion to FIG_TIPPING_PHASE: the same region, the same narrow-drift
%   limit, swept along the stiffness instead of the rotation rate, with omega
%   and the two frozen configurations held fixed.
%
%   Model (Eq. 2), on the cylinder:
%
%       dr/dtheta = -(kappa/omega) r (r - h)(r - rho(theta)),
%       rho(theta) = R + a cos[ell (theta - theta_c)],   ell in N.
%
%   To leading order in a/R the boundary is, exactly as on the omega axis,
%
%       theta_pm = theta_c + [pi + phi_G +- acos X]/ell + 2 pi q/ell,
%       X = g sqrt(1 + (ell n)^2),  g = (R_b - h_a)/a,  n = omega/mu_G,
%
%   for q = 0 ... ell-1, but now mu_G = kappa R_b (R_b - h_b) carries the
%   sweep, so ell n falls as 1/kappa.  **The tongues therefore point the other
%   way.**  Only kappa/omega enters the cylinder equation, so this figure is
%   FIG_TIPPING_PHASE read backwards:
%
%     - as kappa -> infinity the amplitude becomes quasi-static, ell n -> 0,
%       the lag vanishes and each tongue saturates at its ceiling, the ell
%       bands theta_c + [pi +- acos g]/ell + 2 pi q/ell of total measure
%       acos(g)/pi whatever ell may be.  No further stiffness buys anything, so
%       the tongues have a horizontal asymptote rather than growing without
%       bound -- it is drawn, because the eye expects them to keep opening;
%     - as kappa falls each region narrows and CLOSES at a finite kappa*(ell),
%       below which no phase tips at all, with both frozen systems still
%       bistable.  The noses sit on the LEFT and the tongues open to the right;
%     - the cutoff scales as kappa*(ell) = ell kappa*(1), so a harmonic costs
%       exactly the stiffness it costs: at the working point kappa = 60 the
%       wall has already passed ell = 2 but not yet ell = 3, and the "Fig. 1"
%       guide crosses between the two panels.
%
%   Filled orange: the true region, from the numerically continued cycle.
%   Dotted black: the leading-order boundary.  Dotted grey: the ceiling.
%
%   Writes fig_tipping_phase_kappa.pdf, and .csv per panel if DUMP is true.
%   No toolboxes required.
%
%   Expected output (omega = 2 pi, a = 0.10, (R,h): (1.00,0.65) -> (1.30,0.92),
%   so g = 0.80, validated against an independent Python/LSODA continuation):
%       ell = 1 :  kappa* =  28.5763   closed form  23.9359
%       ell = 2 :  kappa* =  57.1526   closed form  47.8719
%       ell = 3 :  kappa* =  85.7288   closed form  71.8078
%   each with ell n* = 0.62821 continued against 0.75 closed form, and
%   D -> acos(g)/pi = 0.204833 as kappa -> infinity at every ell.  At
%   kappa = 60:  ell = 1 gives D = 0.17736, ell = 2 gives 0.05830, ell = 3
%   nothing.  kappa* = 28.58 at ell = 1 is the wall of
%   claude/kappa-tau-relation-drift.md, read here as the left edge of the
%   tongue.
%
%   GNU Octave: its ode15s is an IDA wrapper that fails on this problem.
%   Set SOLVER = @ode45 below; results agree to five digits.

if nargin < 1 || isempty(quick), quick = false; end
if nargin < 2 || isempty(ells),  ells  = [2 3]; end

SOLVER = @ode15s;      % MATLAB: stiff solver.  Octave: use @ode45.
DUMP   = false;        % also write the boundary arrays to .csv

% ---------------------------------------------------------------- parameters
P.om  = 2*pi;      % rotation rate, held fixed
P.R   = 1.00;      % pre-change mean radius   R_b
P.h   = 0.65;      % pre-change boundary      h_b
P.a   = 0.10;      % modulation amplitude
P.thc = 0;         % phase of the deepest point of rho
P.ha  = 0.92;      % POST-change boundary     h_a  = Sigma_a
P.slv = SOLVER;

g    = (P.R - P.ha)/P.a;             % the one geometric group
mu1  = P.R*(P.R - P.h);              % mu_Gamma = kappa * mu1
kapW = 60;                           % working point of Figs. 1-2
nP   = numel(ells);

if quick, nK = 40; N = 4001; else, nK = 150; N = 12001; end

% ------------------------------------------- the cutoffs, one per panel
kapC = zeros(1,nP); kapF = zeros(1,nP);
for k = 1:nP
    Q = P; Q.ell = ells(k);
    % the trough RISES as kappa falls, so the bracket runs the other way
    kapC(k) = fzero(@(kap) troughG(kap, Q) - P.ha, [8*Q.ell 300*Q.ell]);
    kapF(k) = Q.ell*P.om/(mu1*sqrt(1/g^2 - 1));
end

% The tongues do not close on the right -- they tend to the ceiling -- so the
% grid is run past the right-hand axis limit.  patch fills only BETWEEN grid
% points, and a grid stopping at the limit would leave the shading ending
% inside the box instead of being clipped by it.
kapMax = 2*max(kapC);                % common axis, so panels can be compared
kapEnd = 1.06*kapMax;

% ------------------------------------------------------- the region per ell
S = struct('ell',{},'kap',{},'tLo',{},'tHi',{},'kapC',{},'kapF',{});
for k = 1:nP
    Q = P; Q.ell = ells(k);

    % grid clustered at kappa*, where the tongue opens as a square root
    v   = linspace(0, 1, nK);
    kap = kapC(k) + (kapEnd - kapC(k))*v.^2;
    kap(1) = kapC(k)*(1 + 1e-6);

    tLo = zeros(size(kap)); tHi = zeros(size(kap));
    for j = 1:numel(kap)
        [th, r] = cycleG(kap(j), Q, N);
        [tLo(j), tHi(j)] = crossings(th, r, P.ha);
    end

    % close the tongue onto its nose so the patch has no open end
    thNose = 0.5*(tLo(1) + tHi(1));
    kap = [kapC(k), kap];     %#ok<AGROW>
    tLo = [thNose, tLo];      %#ok<AGROW>
    tHi = [thNose, tHi];      %#ok<AGROW>

    S(k).ell = Q.ell; S(k).kap = kap; S(k).tLo = tLo; S(k).tHi = tHi;
    S(k).kapC = kapC(k); S(k).kapF = kapF(k);

    if kapW > kapC(k)
        Dw = (interp1(kap, tHi, kapW, 'pchip') - ...
              interp1(kap, tLo, kapW, 'pchip'))*Q.ell/(2*pi);
    else
        Dw = 0;                       % the working point is below the wall
    end
    fprintf(['ell = %d :  kappa* = %8.4f  (closed form %8.4f),  ' ...
             'D(kappa->inf) = %.6f,  D(60) = %.5f\n'], ...
            Q.ell, kapC(k), kapF(k), acos(g)/pi, Dw);

    if DUMP
        writematrix_compat(sprintf('fig_tipping_phase_kappa_ell%d.csv', Q.ell), ...
                           [kap(:), tLo(:), tHi(:)]);
    end
end

% ==============================================================  plotting
% ------------------------------------------------------------- house style
ORNG = [0.8510 0.3725 0.0078];   % #d95f02  the fatal arc
TINT = [0.9922 0.8549 0.6902];   % #fddab0  the same hue, opaque wash
GREY = [0.5412 0.5412 0.5412];   % guides
tag  = {'(a)','(b)','(c)','(d)'};

XLIM = [0 kapMax];
YLIM = [0 1];

% panel boxes, in inches, then normalised: one shared x axis below them all
MB = 0.52; MT = 0.32; PH = 1.20; GP = 0.14;      % margins, panel height, gap
W  = 3.33;  H = MB + MT + nP*PH + (nP-1)*GP;

fig = figure('Units','inches','Position',[1 1 W H], ...
             'Color','w','PaperPositionMode','auto');

for k = 1:nP
    y0 = (MB + (nP-k)*(PH+GP))/H;
    ax = axes('Parent',fig,'Units','normalized', ...
              'Position',[0.145 y0 0.825 PH/H]);                 %#ok<LAXES>
    hold(ax,'on'); box(ax,'on');
    xlim(ax,XLIM); ylim(ax,YLIM);
    set(ax,'YTick',0:0.25:1,'FontSize',6.8,'LineWidth',0.6, ...
           'TickDir','out','Layer','top');

    L    = S(k).ell;
    kapA = linspace(S(k).kapF, kapEnd, 2000);
    nA   = L*P.om./(kapA*mu1);
    XA   = min(g*sqrt(1 + nA.^2), 1);
    phA  = atan(nA);
    aLo  = P.thc + (pi + phA - acos(XA))/L;
    aHi  = P.thc + (pi + phA + acos(XA))/L;

    % the kappa -> infinity ceiling: the bands the quasi-static cycle reaches
    for q = 0:L-1
        for sg = [-1 1]
            yc = mod((P.thc + (pi + sg*acos(g))/L + 2*pi*q/L)/(2*pi), 1);
            plot(ax, XLIM, [yc yc], ':', 'Color',GREY, 'LineWidth',0.7, ...
                 'HandleVisibility','off');
        end
    end

    % ell bands, one per lobe of the nullcline.  The shift 2 pi q/ell is
    % already a shift in theta, so it is added OUTSIDE the division by ell.
    hP = []; hC = [];
    for q = 0:L-1
        sh = 2*pi*q/L;
        xv = [S(k).kap, fliplr(S(k).kap)];
        yv = mod([(S(k).tHi + sh), fliplr(S(k).tLo + sh)]/(2*pi), 1);
        hh = patch(ax, xv, yv, TINT, 'EdgeColor',ORNG, 'LineWidth',1.2);
        if isempty(hP), hP = hh; end
        hh = plot(ax, kapA, mod((aLo + sh)/(2*pi), 1), ':', 'Color','k', ...
                  'LineWidth',1.1);
        if isempty(hC), hC = hh; end
        plot(ax, kapA, mod((aHi + sh)/(2*pi), 1), ':', 'Color','k', ...
             'LineWidth',1.1, 'HandleVisibility','off');
    end

    % guides: the working point of Figs. 1-2, and the two cutoffs
    plot(ax, [kapW kapW], YLIM, '-', 'Color',GREY, 'LineWidth',0.6, ...
         'HandleVisibility','off');
    text(ax, kapW+0.012*diff(XLIM), 0.015, 'Fig. 1', 'FontSize',6.2, ...
         'Color',GREY, 'Rotation',90, 'VerticalAlignment','bottom');
    plot(ax, S(k).kapC, 0, 'v', 'Color',ORNG, 'MarkerFaceColor',ORNG, ...
         'MarkerSize',4, 'Clipping','off', 'HandleVisibility','off');
    plot(ax, S(k).kapF, 0, 'v', 'Color','k', 'MarkerFaceColor','k', ...
         'MarkerSize',4, 'Clipping','off', 'HandleVisibility','off');
    text(ax, S(k).kapC + 0.010*diff(XLIM), 0.05, '$\kappa^{*}$', ...
         'Interpreter','latex', 'FontSize',7.2, 'Color',ORNG, ...
         'HorizontalAlignment','left', 'VerticalAlignment','bottom');

    % a gap between two bands, so the grey label never lands on a guide
    yGap = 1/L;
    text(ax, 0.45*S(k).kapF, yGap, sprintf('no phase\ntips'), ...
         'FontSize',7.2, 'Color',GREY, 'HorizontalAlignment','center', ...
         'VerticalAlignment','middle');

    % panel label, and what is held fixed, inside the box
    text(ax, 0.018, 0.955, sprintf('%s $\\ell=%d$', tag{k}, L), ...
         'Interpreter','latex', 'FontSize',7.0, 'Units','normalized', ...
         'HorizontalAlignment','left', 'VerticalAlignment','top');
    if k == 1
        text(ax, 0.982, 0.955, '$\omega=2\pi$', 'Interpreter','latex', ...
             'FontSize',6.8, 'Units','normalized', ...
             'HorizontalAlignment','right', 'VerticalAlignment','top');
        % the bands are too thin to letter, so the label sits above the
        % topmost one and takes its colour
        ytop = mod((P.thc + (pi + acos(g))/L + 2*pi*(L-1)/L)/(2*pi), 1);
        text(ax, 0.50*XLIM(2), min(ytop + 0.085, 0.90), 'tipping phases', ...
             'FontSize',7.2, 'Color',ORNG, 'HorizontalAlignment','center', ...
             'VerticalAlignment','middle');
    end

    ylabel(ax,'$\theta/2\pi$','Interpreter','latex','FontSize',7.6);
    if k == nP
        xlabel(ax,'$\kappa$','Interpreter','latex','FontSize',7.6);
    else
        set(ax,'XTickLabel',[]);
    end

    if k == 1
        % a legend placed by Location would resize the axes under it, so it is
        % positioned by hand and the panel box restored afterwards
        keep = get(ax,'Position');
        lg = legend(ax, [hP hC], {'continued cycle','closed form'}, ...
                    'FontSize',6.3, 'Orientation','horizontal');
        set(lg,'Box','off','Units','normalized', ...
               'Position',[0.145 1-(MT+0.02)/H 0.825 MT/H]);
        set(ax,'Position',keep);
        try, lg.ItemTokenSize = [12 6]; catch, end %#ok<CTCH>
    end
end

% ----------------------------------------------------------------- export
if exist('exportgraphics','file')
    exportgraphics(fig,'fig_tipping_phase_kappa.pdf','ContentType','vector');
else
    set(fig,'PaperUnits','inches','PaperSize',[W H], ...
            'PaperPosition',[0 0 W H]);
    print(fig,'-dpdf','-painters','fig_tipping_phase_kappa.pdf');
end
fprintf('wrote fig_tipping_phase_kappa.pdf  (%d panel(s), %.2f x %.2f in)\n', ...
        nP, W, H);
end

% =========================================================== local functions
function [th, r] = cycleG(kap, P, N)
%CYCLEG  One period of the attracting cycle Gamma_b, after a burn-in.
%   The nullcline has period 2*pi/ell in theta, and so does the cycle.  The
%   period is started at theta_c, the shallowest phase, which puts the trough
%   at its centre and keeps both crossings of h_a strictly interior.
per  = 2*pi/P.ell;
nper = 6;
f    = @(t, y) -(kap/P.om) * y * (y - P.h) * ...
               (y - (P.R + P.a*cos(P.ell*(t - P.thc))));
opts = odeset('RelTol',1e-10,'AbsTol',1e-12);
[~, y1] = P.slv(f, [P.thc, P.thc + (nper-1)*per], P.R + P.a, opts);  % burn-in
th      = linspace(P.thc, P.thc + per, N);
[~, y2] = P.slv(f, th + (nper-1)*per, y1(end), opts);               % one period
r = y2(:).';
end

function m = troughG(kap, P)
%TROUGHG  The deepest radius on the cycle, as a function of the stiffness.
[~, r] = cycleG(kap, P, 2001);
m = min(r);
end

function [tLo, tHi] = crossings(th, r, ha)
%CROSSINGS  Where the cycle cuts the post-change boundary, to grid precision.
%   Linear interpolation on a grid this fine is already below the line width;
%   the two crossings are returned in order.  If the cycle does not reach h_a
%   the interval is empty and both are set to its trough.
d = r - ha;
i = find(d(1:end-1) >= 0 & d(2:end) < 0, 1, 'first');   % downward
j = find(d(1:end-1) < 0 & d(2:end) >= 0, 1, 'last');    % upward
if isempty(i) || isempty(j)
    [~, k] = min(r); tLo = th(k); tHi = th(k); return
end
tLo = th(i) - d(i)*(th(i+1) - th(i))/(d(i+1) - d(i));
tHi = th(j) - d(j)*(th(j+1) - th(j))/(d(j+1) - d(j));
end

function writematrix_compat(fname, M)
%WRITEMATRIX_COMPAT  Three columns to CSV, on any MATLAB or Octave.
fid = fopen(fname,'w');
fprintf(fid,'kappa,theta_lo,theta_hi\n');
fprintf(fid,'%.10g,%.10g,%.10g\n', M.');
fclose(fid);
end
