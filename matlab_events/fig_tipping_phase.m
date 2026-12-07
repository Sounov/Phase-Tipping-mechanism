function fig_tipping_phase(quick, ells)
%FIG_TIPPING_PHASE  The sensitive (tipping) phases in the (omega, theta) plane,
%                   at fixed stiffness kappa, one panel per lobe number ell.
%
%   fig_tipping_phase            ell = 2 and 3, full resolution, ~4 min
%   fig_tipping_phase(true)      the same, coarse preview,        ~40 s
%   fig_tipping_phase(true, 1)   a single panel at ell = 1
%   fig_tipping_phase(false, [1 2 3])   three panels
%
%   Draws the set of phases on the pre-change attractor Gamma_b that lie below
%   the post-change boundary Sigma_a = h_a -- the fatal arc of Eq. (13) -- as a
%   function of the rotation rate omega, with kappa and the two frozen
%   configurations held fixed, for each ell in turn.  The region is the
%   narrow-drift limit: it is the largest fatal arc any drift between the same
%   endpoints can produce, so the tongues below bound every protocol.
%
%   Model (Eq. 2), on the cylinder:
%
%       dr/dtheta = -(kappa/omega) r (r - h)(r - rho(theta)),
%       rho(theta) = R + a cos[ell (theta - theta_c)],   ell in N.
%
%   To leading order in a/R the cycle is a filtered copy of its nullcline, so
%   Gamma_b < h_a reads cos psi < -X with psi = ell(theta - theta_c) - phi_G:
%
%       theta_pm = theta_c + [pi + phi_G(omega) +- acos X(omega)]/ell + 2 pi q/ell,
%       X = g sqrt(1 + (ell n)^2),  g = (R_b - h_a)/a,  n = omega/mu_G,
%
%   for q = 0 ... ell-1, with mu_G = kappa R_b (R_b - h_b) the amplitude
%   relaxation rate (Eq. 9).  Three features follow, and all three are visible:
%
%     - each tongue is widest at omega -> 0, where its ell bands have total
%       measure acos(g)/pi, the ceiling, whatever ell may be.  Raising ell
%       MULTIPLIES the bands and NARROWS each one, and the two cancel exactly:
%       the number of ways to tip grows, the chance of tipping does not;
%     - each CLOSES at a finite cutoff omega*(ell), where X = 1, rather than
%       thinning away.  Past it no phase tips at all, with both frozen systems
%       still bistable;
%     - only the group ell n enters, so omega*(ell) = omega*(1)/ell: the
%       harmonic buys exactly what the rotation rate buys.  At the working
%       point omega = 2 pi, ell = 2 is barely inside its cutoff and ell = 3 is
%       already past it -- the "Fig. 1" guide crosses the nose between the two
%       panels.
%
%   The spine of each tongue rises with omega because the lag phi_G carries the
%   troughs of Gamma_b away from those of the nullcline, 0 -> pi/2, i.e.
%   pi/(2 ell) in theta.
%
%   Filled orange: the true region, from the numerically continued cycle.
%   Dotted black: the leading-order boundary above.  The closed form is
%   systematically wide and places the cutoff too far out, both errors in the
%   safe direction for a claim that fast oscillators are protected; near a
%   cutoff it is wrong by a factor of two.
%
%   Writes fig_tipping_phase.pdf, and fig_tipping_phase.csv if DUMP is true.
%   No toolboxes required.
%
%   Expected output (kappa = 60, a = 0.10, (R,h): (1.00,0.65) -> (1.30,0.92),
%   so g = 0.80 and mu_G = 21, validated against an independent Python/LSODA
%   continuation):
%       ell = 1 :  omega* = 13.1924   closed form 15.7500
%       ell = 2 :  omega* =  6.5962   closed form  7.8750
%       ell = 3 :  omega* =  4.3975   closed form  5.2500
%   each with ell n* = 0.62821 continued against 0.75 closed form, and
%   D -> acos(g)/pi = 0.204833 as omega -> 0 at every ell.  At omega = 2 pi:
%       ell = 1 :  D = 0.17736  (closed form 0.18544)
%       ell = 2 :  D = 0.05830  (closed form 0.11780)
%       ell = 3 :  no phase tips
%
%   GNU Octave: its ode15s is an IDA wrapper that fails on this problem.
%   Set SOLVER = @ode45 below; results agree to five digits.

if nargin < 1 || isempty(quick), quick = false; end
if nargin < 2 || isempty(ells),  ells  = [2 3]; end

SOLVER = @ode15s;      % MATLAB: stiff solver.  Octave: use @ode45.
DUMP   = false;        % also write the boundary arrays to .csv

% ---------------------------------------------------------------- parameters
P.kap = 60;        % stiffness, held fixed
P.R   = 1.00;      % pre-change mean radius   R_b
P.h   = 0.65;      % pre-change boundary      h_b
P.a   = 0.10;      % modulation amplitude
P.thc = 0;         % phase of the deepest point of rho
P.ha  = 0.92;      % POST-change boundary     h_a  = Sigma_a
P.slv = SOLVER;

muG = P.kap*P.R*(P.R - P.h);          % Eq. (9):  mu_Gamma = kappa R_b (R_b-h_b)
g   = (P.R - P.ha)/P.a;               % the one geometric group
omW = 2*pi;                           % working point of Figs. 1-2
nP  = numel(ells);

if quick, nLo = 26; nHi = 16; N = 4001; else, nLo = 95; nHi = 58; N = 12001; end

% ------------------------------------------- the region, one tongue per ell
S = struct('ell',{},'om',{},'tLo',{},'tHi',{},'omC',{},'omF',{});
for k = 1:nP
    Q = P; Q.ell = ells(k);

    % true cutoff: where the trough of the continued cycle just touches h_a
    omC = fzero(@(om) troughG(om, Q) - P.ha, [0.5/Q.ell 40/Q.ell]);
    omF = muG*sqrt(1/g^2 - 1)/Q.ell;              % closed form

    % grid: linear over the body, clustered toward omega* where the tongue
    % closes as a square root and a uniform grid would cut the nose off square
    lo = linspace(0.02*omC, 0.90*omC, nLo);
    s  = linspace(0, 1, nHi); s(end) = [];
    hi = omC - 0.10*omC*(1-s).^2;
    om = unique([lo, hi, omC*(1-1e-6)]);

    tLo = zeros(size(om)); tHi = zeros(size(om));
    for j = 1:numel(om)
        [th, r] = cycleG(om(j), Q, N);
        [tLo(j), tHi(j)] = crossings(th, r, P.ha);
    end

    % close the tongue onto its nose, and extend to omega = 0 by the
    % quasi-static limit, where the cycle IS its nullcline and the crossings
    % are exactly acos(g)/ell either side of the deepest phase.  The
    % integrator cannot be run there, kappa/omega diverging.
    thNose = 0.5*(tLo(end) + tHi(end));
    om  = [0, om, omC];                                          %#ok<AGROW>
    tLo = [P.thc + (pi - acos(g))/Q.ell, tLo, thNose];           %#ok<AGROW>
    tHi = [P.thc + (pi + acos(g))/Q.ell, tHi, thNose];           %#ok<AGROW>

    S(k).ell = Q.ell; S(k).om = om; S(k).tLo = tLo; S(k).tHi = tHi;
    S(k).omC = omC;   S(k).omF = omF;

    if omW < omC
        Dw = (interp1(om, tHi, omW, 'pchip') - ...
              interp1(om, tLo, omW, 'pchip'))*Q.ell/(2*pi);
    else
        Dw = 0;                       % the working point is past the cutoff
    end
    fprintf(['ell = %d :  omega* = %8.4f  (closed form %7.4f),  ' ...
             'D(omega->0) = %.6f,  D(2 pi) = %.5f\n'], ...
            Q.ell, omC, omF, (tHi(1)-tLo(1))*Q.ell/(2*pi), Dw);

    if DUMP
        writematrix_compat(sprintf('fig_tipping_phase_ell%d.csv', Q.ell), ...
                           [om(:), tLo(:), tHi(:)]);
    end
end

% ==============================================================  plotting
% ------------------------------------------------------------- house style
%   The region IS the fatal arc, so it takes the orange of FIGURE_STYLE.md,
%   its edge at full strength and its interior as a light tint of the same hue
%   (opaque: any FaceAlpha < 1 would cost the whole figure its vector form).
%   Black is the closed form, grey a guide.
ORNG = [0.8510 0.3725 0.0078];   % #d95f02  the fatal arc
TINT = [0.9922 0.8549 0.6902];   % #fddab0  the same hue, opaque wash
GREY = [0.5412 0.5412 0.5412];   % guides
tag  = {'(a)','(b)','(c)','(d)'};

XLIM = [0 2*max([S.omC])];       % common axis, so the panels can be compared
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

    L   = S(k).ell;
    omA = linspace(0, S(k).omF, 2000);
    nA  = L*omA/muG;
    XA  = min(g*sqrt(1 + nA.^2), 1);
    phA = atan(nA);
    aLo = P.thc + (pi + phA - acos(XA))/L;
    aHi = P.thc + (pi + phA + acos(XA))/L;

    % ell bands, one per lobe of the nullcline.  The shift 2 pi q/ell is
    % already a shift in theta, so it is added OUTSIDE the division by ell.
    hP = []; hC = [];
    for q = 0:L-1
        sh = 2*pi*q/L;
        xv = [S(k).om, fliplr(S(k).om)];
        yv = mod([(S(k).tHi + sh), fliplr(S(k).tLo + sh)]/(2*pi), 1);
        hh = patch(ax, xv, yv, TINT, 'EdgeColor',ORNG, 'LineWidth',1.2);
        if isempty(hP), hP = hh; end
        hh = plot(ax, omA, mod((aLo + sh)/(2*pi), 1), ':', 'Color','k', ...
                  'LineWidth',1.1);
        if isempty(hC), hC = hh; end
        plot(ax, omA, mod((aHi + sh)/(2*pi), 1), ':', 'Color','k', ...
             'LineWidth',1.1, 'HandleVisibility','off');
    end

    % guides: the working point of Figs. 1-2, and the two cutoffs
    plot(ax, [omW omW], YLIM, '-', 'Color',GREY, 'LineWidth',0.6, ...
         'HandleVisibility','off');
    text(ax, omW+0.012*diff(XLIM), 0.015, 'Fig. 1', 'FontSize',6.2, ...
         'Color',GREY, 'Rotation',90, 'VerticalAlignment','bottom');
    plot(ax, S(k).omC, 0, 'v', 'Color',ORNG, 'MarkerFaceColor',ORNG, ...
         'MarkerSize',4, 'Clipping','off', 'HandleVisibility','off');
    plot(ax, S(k).omF, 0, 'v', 'Color','k', 'MarkerFaceColor','k', ...
         'MarkerSize',4, 'Clipping','off', 'HandleVisibility','off');
    % the label goes to the RIGHT of its marker: at ell = 2 the cutoff and the
    % working point very nearly coincide, and a left-hand label lands on the
    % Fig. 1 guide
    text(ax, S(k).omC + 0.010*diff(XLIM), 0.05, '$\omega^{*}$', ...
         'Interpreter','latex', 'FontSize',7.2, 'Color',ORNG, ...
         'HorizontalAlignment','left', 'VerticalAlignment','bottom');

    text(ax, 0.5*(S(k).omF + XLIM(2)), 0.5, 'no phase tips', ...
         'FontSize',7.2, 'Color',GREY, 'HorizontalAlignment','center', ...
         'VerticalAlignment','middle');

    % panel label, and what is held fixed, inside the box
    text(ax, 0.018, 0.955, sprintf('%s $\\ell=%d$', tag{k}, L), ...
         'Interpreter','latex', 'FontSize',7.0, 'Units','normalized', ...
         'HorizontalAlignment','left', 'VerticalAlignment','top');
    if k == 1
        text(ax, 0.982, 0.955, '$\kappa=60$', 'Interpreter','latex', ...
             'FontSize',6.8, 'Units','normalized', ...
             'HorizontalAlignment','right', 'VerticalAlignment','top');
        % the bands are too thin to letter, so the label sits above the
        % topmost one and takes its colour
        ytop = mod((S(k).tHi(1) + 2*pi*(L-1)/L)/(2*pi), 1);
        text(ax, 0.25*XLIM(2), min(ytop + 0.085, 0.90), 'tipping phases', ...
             'FontSize',7.2, 'Color',ORNG, 'HorizontalAlignment','left', ...
             'VerticalAlignment','middle');
    end

    ylabel(ax,'$\theta/2\pi$','Interpreter','latex','FontSize',7.6);
    if k == nP
        xlabel(ax,'$\omega$','Interpreter','latex','FontSize',7.6);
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
    exportgraphics(fig,'fig_tipping_phase.pdf','ContentType','vector');
else
    set(fig,'PaperUnits','inches','PaperSize',[W H], ...
            'PaperPosition',[0 0 W H]);
    print(fig,'-dpdf','-painters','fig_tipping_phase.pdf');
end
fprintf('wrote fig_tipping_phase.pdf  (%d panel(s), %.2f x %.2f in)\n', nP, W, H);
end

% =========================================================== local functions
function [th, r] = cycleG(om, P, N)
%CYCLEG  One period of the attracting cycle Gamma_b, after a burn-in.
%   The nullcline has period 2*pi/ell in theta, and so does the cycle.  The
%   period is started at theta_c, the shallowest phase, which puts the trough
%   at its centre and keeps both crossings of h_a strictly interior.  The
%   contraction per period is exp(-2*pi/(ell n)), so five periods clear the
%   transient everywhere the region is non-empty.
per  = 2*pi/P.ell;
nper = 6;
f    = @(t, y) -(P.kap/om) * y * (y - P.h) * ...
               (y - (P.R + P.a*cos(P.ell*(t - P.thc))));
opts = odeset('RelTol',1e-10,'AbsTol',1e-12);
[~, y1] = P.slv(f, [P.thc, P.thc + (nper-1)*per], P.R + P.a, opts);  % burn-in
th      = linspace(P.thc, P.thc + per, N);
[~, y2] = P.slv(f, th + (nper-1)*per, y1(end), opts);               % one period
r = y2(:).';
end

function m = troughG(om, P)
%TROUGHG  The deepest radius on the cycle, as a function of the rotation rate.
[~, r] = cycleG(om, P, 2001);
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
fprintf(fid,'omega,theta_lo,theta_hi\n');
fprintf(fid,'%.10g,%.10g,%.10g\n', M.');
fclose(fid);
end
