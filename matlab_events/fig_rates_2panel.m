function fig_rates(quick)
%FIG_RATES  Arc width along the frequency axis (Fig. 3 of the P-tipping draft).
%
%   fig_rates        full resolution: 212 points per curve, ~3 min
%   fig_rates(true)  coarse preview:   ~40 points per curve, ~20 s
%
%   Reproduces the two-panel figure:
%     (a) D against n = omega/mu_Gamma, closed form versus the numerically
%         continued cycle at three modulation amplitudes a/R, with the
%         cutoff n* marked for each;
%     (b) |dD/dln omega|, closed form against the continued cycle.
%
%   Model (Eq. 2 of the draft), reduced to the cylinder by dividing by
%   thetadot = omega:
%
%       dr/dtheta = -(kappa/omega) r (r - h)(r - rho(theta)),
%       rho(theta) = R + a cos(theta - theta_c),   theta_c = 0.
%
%   D is the fraction of phases on the pre-change cycle Gamma_b lying below
%   the post-change boundary h_a.  With g = (R_b - h_a)/a held fixed at 0.8,
%   the closed form is D = acos(g sqrt(1+n^2))/pi, with cutoff
%   n* = sqrt(1/g^2 - 1) = 0.75.
%
%   Writes fig_rates.pdf.  No toolboxes required.
%
%   Expected output (validated against an independent Python/Radau run):
%       a/R = 0.02 :  n* = 0.72732
%       a/R = 0.10 :  n* = 0.62821
%       a/R = 0.20 :  n* = 0.48694
%   and, at a/R = 0.10, D = 0.20264, 0.17739, 0.14994, 0.06415 at
%   n = 0.092, 0.299, 0.411, 0.592.
%
%   GNU Octave: its ode15s is an IDA wrapper that fails on this problem.
%   Set SOLVER = @ode45 below; results agree to five digits.

if nargin < 1, quick = false; end

SOLVER = @ode15s;      % MATLAB: stiff solver.  Octave: use @ode45.

% ---------------------------------------------------------------- parameters
P.kap = 60;        % stiffness of the radial field
P.Rb  = 1.00;      % pre-change mean radius
P.hb  = 0.65;      % pre-change boundary
P.slv = SOLVER;
g     = 0.80;      % (R_b - h_a)/a, held fixed along the sweep
muG   = P.kap*P.Rb*(P.Rb - P.hb);     % Eq. (9):  mu_Gamma = kappa R_b (R_b-h_b)
nwork = 2*pi/muG;                     % working point of Figs. 1-2
nstar = sqrt(1/g^2 - 1);              % closed-form cutoff, Eq. (21)

amps  = [0.02 0.10 0.20];
if quick, nLo = 22; nHi = 18; else, nLo = 115; nHi = 95; end

% ------------------------------------------------- sweep the frequency axis
S = struct('a',{},'n',{},'D',{},'nc',{});
for k = 1:numel(amps)
    a  = amps(k);
    ha = P.Rb - g*a;

    % cutoff: the frequency at which the cycle trough just touches h_a
    nc = fzero(@(om) min(cycleR(a,om,P)) - ha, [2 40]) / muG;

    % grid: linear below, clustered toward n* where D vanishes as a sqrt
    lo = linspace(0.003, 0.90*nc, nLo);
    s  = linspace(0, 1, nHi); s(end) = [];
    hi = nc - 0.10*nc*(1-s).^2;
    n  = unique([lo, hi, nc*(1-2e-5)]);

    D = zeros(size(n));
    for j = 1:numel(n)
        D(j) = mean(cycleR(a, n(j)*muG, P) < ha);
    end

    % close the curve onto the axis beyond the cutoff
    n = [n, nc, nc*1.03, 0.80];   %#ok<AGROW>
    D = [D, 0, 0, 0];             %#ok<AGROW>
    [n, o] = sort(n); D = D(o);

    S(k).a = a; S(k).n = n; S(k).D = D; S(k).nc = nc;
    fprintf('a/R = %.2f :  n* = %.5f   (%d points)\n', a, nc, numel(n));
end

% --------------------------------------------------------- closed form, (a)
ncf = linspace(0, 0.8, 3000);
Dcf = acos(min(max(g*sqrt(1+ncf.^2), -1), 1))/pi;

% ----------------------------------------------- closed-form sensitivity (b)
nn   = linspace(1e-3, nstar*0.99999, 4000);
Dnn  = acos(min(max(g*sqrt(1+nn.^2), -1), 1))/pi;
sAna = (nn.^2./(1+nn.^2)) .* cot(pi*max(Dnn,1e-9)) / pi;

% -------------------------------- sensitivity of the continued cycle, a/R=.1
kk  = find(amps == 0.10);
n10 = S(kk).n; D10 = S(kk).D; nc10 = S(kk).nc;
m   = n10 > 0 & n10 < nc10;               % keep the live branch only
n10 = n10(m); D10 = D10(m);
w   = 0.02;                               % central-difference half-window
nu  = linspace(0.05, 0.94*nc10, 400);     % window stays inside the data
dhi = interp1(n10, D10, nu + w, 'pchip');
dlo = interp1(n10, D10, nu - w, 'pchip');
sNum = -nu .* (dhi - dlo) / (2*w);         % = |n dD/dn| = |dD/dln omega|

% ==============================================================  plotting
% ------------------------------------------------------------- house style
%   Colour carries meaning in this paper: blue = before-change objects, red =
%   after-change objects, orange = the fatal arc or the run that tips, green =
%   the inner cycle r = b, black = closed form, grey = guides.  The three
%   curves here are a *sequence* in a/R, not three separate roles, so they take
%   a single-hue ladder (light to dark) with distinct line styles rather than
%   three categorical colours, which would collide with those meanings.
%   See FIGURE_STYLE.md.
C1   = [0.420 0.682 0.839];      % a/R = 0.02
C2   = [0.129 0.443 0.710];      % a/R = 0.10
C3   = [0.031 0.188 0.420];      % a/R = 0.20
GREY = [0.5412 0.5412 0.5412];   % guides
cols = {C1, C2, C3};
styl = {'-', '--', '-.'};

fig = figure('Units','inches','Position',[1 1 3.37 3.90], ...
             'Color','w','PaperPositionMode','auto');

% ------------------------------------------------------------------ panel a
axA = axes('Parent',fig,'Units','normalized','Position',[0.165 0.595 0.80 0.345]);
hold(axA,'on'); box(axA,'off');
xlim(axA,[0 0.8]); ylim(axA,[0 0.228]);          % limits first: the guide
set(axA,'XTick',0:0.2:0.8);                      % lines are drawn to them

guide(axA, 'h', acos(g)/pi, ':', GREY, 0.7);     % the ceiling
text(axA, 0.013, 0.2095, 'ceiling $\pi^{-1}\arccos g$', ...
     'Interpreter','latex','FontSize',6.4,'Color',GREY);
guide(axA, 'v', nwork, '-', GREY, 0.6);          % the working point
text(axA, nwork+0.012, 0.006, 'Fig. 1', 'FontSize',6.2, 'Color',GREY, ...
     'Rotation',90, 'VerticalAlignment','bottom');

hCF = plot(axA, ncf, Dcf, '-', 'Color','k', 'LineWidth',1.5);
hT  = cell(1,numel(amps));      % cell, not a double array: handles are objects
for k = 1:numel(amps)
    hT{k} = plot(axA, S(k).n, S(k).D, styl{k}, 'Color',cols{k}, 'LineWidth',1.1);
    plot(axA, S(k).nc, 0, 'v', 'Color',cols{k}, 'MarkerFaceColor',cols{k}, ...
         'MarkerSize',4, 'Clipping','off', 'HandleVisibility','off');
end
plot(axA, nstar, 0, 'v', 'Color','k','MarkerFaceColor','k', ...
     'MarkerSize',4, 'Clipping','off', 'HandleVisibility','off');
% legend key for the cutoff markers, drawn by hand inside the axes
plot(axA, 0.028, 0.0215, 'v', 'Color',GREY, 'MarkerFaceColor',GREY, ...
     'MarkerSize',3.6, 'HandleVisibility','off');
text(axA, 0.045, 0.0215, '$n^{*}$', ...
     'Interpreter','latex','FontSize',6.8,'Color',GREY);

xlabel(axA,'$n=\omega/\mu_\Gamma$','Interpreter','latex','FontSize',7.6);
ylabel(axA,'$D$','Interpreter','latex','FontSize',7.6);
corner(axA,'(a)');
lg = legend(axA, [hCF, hT{:}], {'closed form','$a/R=0.02$','$a/R=0.10$','$a/R=0.20$'}, ...
            'Interpreter','latex','FontSize',6.3,'Location','northeast');
set(lg,'Box','off'); try, lg.ItemTokenSize = [12 6]; catch, end %#ok<CTCH>
set(axA,'FontSize',6.8,'LineWidth',0.6,'TickDir','out','Layer','top');

% ------------------------------------------------------------------ panel b
axB = axes('Parent',fig,'Units','normalized','Position',[0.165 0.095 0.80 0.345]);
hold(axB,'on'); box(axB,'off'); set(axB,'YScale','log');
xlim(axB,[0 0.8]); ylim(axB,[2.5e-3 3]);
set(axB,'XTick',0:0.2:0.8,'YTick',[0.01 0.1 1]);

guide(axB, 'v', nwork, '-', GREY, 0.6);
guide(axB, 'v', nstar, ':', [0 0 0], 0.7);
text(axB, 0.755, 0.0048, '$n^{*}$','Interpreter','latex','FontSize',7,'Color','k');

h1 = plot(axB, nn, sAna, '-', 'Color','k','LineWidth',1.5);
h2 = plot(axB, nu, sNum, '--','Color',C2,'LineWidth',1.1);
plot(axB, nwork, interp1(nn,sAna,nwork), 'o', 'Color','k', ...
     'MarkerFaceColor','k','MarkerSize',3.6,'HandleVisibility','off');
plot(axB, [0.115 0.283], [0.125 0.0435], '-', 'Color','k', ...
     'LineWidth',0.55,'HandleVisibility','off');
text(axB, 0.055, 0.155, '0.040', 'FontSize',6.4, 'Color','k');

xlabel(axB,'$n=\omega/\mu_\Gamma$','Interpreter','latex','FontSize',7.6);
ylabel(axB,'$|\partial D/\partial\ln\omega|$','Interpreter','latex','FontSize',7.6);
corner(axB,'(b)');
lg2 = legend(axB,[h1 h2],{'closed form','true, $a/R=0.10$'}, ...
             'Interpreter','latex','FontSize',6.3,'Location','northwest');
set(lg2,'Box','off'); try, lg2.ItemTokenSize = [12 6]; catch, end %#ok<CTCH>
set(axB,'FontSize',6.8,'LineWidth',0.6,'TickDir','out','Layer','top');

% ----------------------------------------------------------------- export
if exist('exportgraphics','file')
    exportgraphics(fig,'fig_rates.pdf','ContentType','vector');
else
    set(fig,'PaperUnits','inches','PaperSize',[3.37 3.90], ...
            'PaperPosition',[0 0 3.37 3.90]);
    print(fig,'-dpdf','-painters','fig_rates.pdf');
end
fprintf('wrote fig_rates.pdf\n');
end

% =========================================================== local functions
function r = cycleR(a, om, P)
%CYCLER  One period of the attracting cycle Gamma_b, after a burn-in.
%   The amplitude contracts by exp(-2*pi/n) per revolution, so three
%   revolutions put the transient far below the plotting resolution.
nper = 4; N = 20001;
f    = @(th, y) -(P.kap/om) * y * (y - P.hb) * (y - (P.Rb + a*cos(th)));
opts = odeset('RelTol',1e-9,'AbsTol',1e-11);
[~, y1] = P.slv(f, [0, (nper-1)*2*pi], P.Rb, opts);      % burn-in
th      = linspace((nper-1)*2*pi, nper*2*pi, N);
[~, y2] = P.slv(f, th, y1(end), opts);                   % one clean period
r = y2(:).';
end

function guide(ax, which_, v, ls, c, lw)
%GUIDE  A reference line spanning the current axes, kept out of the legend.
if which_ == 'v'
    yl = get(ax,'YLim');
    plot(ax,[v v],yl,ls,'Color',c,'LineWidth',lw,'HandleVisibility','off');
else
    xl = get(ax,'XLim');
    plot(ax,xl,[v v],ls,'Color',c,'LineWidth',lw,'HandleVisibility','off');
end
end

function corner(ax, s)
%CORNER  Panel letter, flush left above the axes.
title(ax, s, 'FontSize',8, 'FontWeight','normal', ...
      'HorizontalAlignment','left', 'Units','normalized', 'Position',[0 1.02 0]);
end
