function fig_kappatau(A)
%FIG_KAPPATAU  Drift rate against stiffness (Fig. 5 of the P-tipping draft).
%
%   fig_kappatau        full resolution: 88 x 38 mesh, ~12 min
%   fig_kappatau(true)  coarse preview:  28 x 18 mesh, ~50 s
%
%   Reproduces the two-panel figure:
%     (a) the fatal-arc width D over the (kappa, tau) plane, logarithmic on
%         both axes, with the critical width tau*(kappa), the stiffness
%         cutoff kappa*, and the quasi-static bound kappa tau = 0.627;
%     (b) the same threshold tau*(kappa) in laboratory time, showing the
%         interior maximum.
%
%   Model (Eq. 2 of the draft) carried through the smooth drift of Eq. (6):
%
%       rdot   = kappa r (r - h(t)) (rho(t) - r),
%       rho(t) = R(t) + a cos(ell (omega t + theta_0 - theta_c)),
%       R(t)   = R_b + s(t)(R_a - R_b),   h(t) = h_b + s(t)(h_a - h_b),
%       s(t)   = (1/2) [1 + tanh(t/tau)],   drift centred on t = 0.
%
%   Once s = 1 the boundary is again the exact circle h_a, so by order
%   preservation the phase theta_0 tips if and only if r < h_a there.  D is
%   the measure of the phases that do, read off a uniform grid with linear
%   interpolation at the two crossings.
%
%   Writes fig_kappatau.pdf and fig_kappatau.mat.  No toolboxes required.
%
%   Expected output (validated against an independent Python/DOP853 run and
%   a scalar Python/Radau re-implementation, agreeing to 2e-7):
%       kappa*                      = 28.5763
%       tau*(kappa = 60)            = 0.0062766 T   (mu_Gamma tau* = 0.13181)
%       max over kappa of tau*      = 0.0062800 T   at kappa = 58.61
%       quasi-static bound          = kappa tau = 0.6269
%       D(kappa = 60, tau = 0.004T) = 0.10327, arc [0.50857, 0.61184]
%
%   GNU Octave: its ode15s is an IDA wrapper that fails on this problem.
%   Set SOLVER = @ode45 below; results agree to five digits.

if nargin < 1, quick = false; end

SOLVER = @ode15s;      % MATLAB: stiff solver.  Octave: use @ode45.

% ---------------------------------------------------------------- parameters
P.kap   = 60;          % stiffness at the working point of Figs. 1-2
P.Rb    = 1.00;   P.hb = 0.65;        % before the change
P.Ra    = 1.30;   P.ha = 0.92;        % after it
P.a     = 0.10;   P.thc = 0;   P.ell = 1;
P.om    = 2*pi;                       % T = 1
P.slv   = SOLVER;
P.L     = 16;                         % drift window, +/- L tau
P.rtol  = 1e-9;   P.atol = 1e-11;

T       = 2*pi/P.om;
muG     = @(k) k*P.Rb*(P.Rb - P.hb);          % Eq. (9)
KSTARLO = 10;  KSTARHI = 200;                 % bracket for the cutoff

if quick
    nK = 28;  nU = 18;  nPh = 256;   nPhT = 192;  nBis = 18;
else
    nK = 88;  nU = 38;  nPh = 1024;  nPhT = 512;  nBis = 30;
end

% ------------------------------------------------- the stiffness cutoff kappa*
%   A drift cannot tip a phase that an instantaneous change leaves safe, so
%   the cutoff is the kappa at which the trough of Gamma_b just touches h_a.
kstar = fzero(@(k) min(gammab(k, P, 2048)) - P.ha, [KSTARLO KSTARHI]);
fprintf('kappa*      = %.4f\n', kstar);

% ------------------------------------------------- the threshold tau*(kappa)
%   kappa runs PAST the right-hand axis limit set at plotting time (640), so
%   that contourf's shading is clipped by the axes rather than stopping
%   short of them: it fills only between data points.
kk = exp(linspace(log(kstar*1.0008), log(760), nK));
ts = zeros(size(kk));
for j = 1:numel(kk)
    ts(j) = taustar(kk(j), P, nPhT, nBis);
    fprintf('  kappa = %7.2f   tau* = %.6f T   mu_G tau* = %.5f\n', ...
            kk(j), ts(j), muG(kk(j))*ts(j));
end

% quasi-static bound: mu_Gamma tau* saturates as ell n -> 0
Cinf = muG(kk(end))*ts(end);
kt_b = Cinf/(P.Rb*(P.Rb - P.hb));
fprintf('C_inf       = %.4f   =>  kappa tau = %.4f\n', Cinf, kt_b);

% the interior maximum: nine points across the bracketing grid cells, then
% the vertex of a parabola through the best three.  tau* is flat near the
% peak, so this locates it to better than 0.1 in kappa for nine evaluations.
[~, jm] = max(ts);
klo = kk(max(jm-1,1));  khi = kk(min(jm+1,numel(kk)));
kf  = linspace(klo, khi, 9);
tf  = zeros(size(kf));
for q = 1:numel(kf), tf(q) = taustar(kf(q), P, nPhT, nBis); end
[~, i] = max(tf);  i = min(max(i,2),8);
dk   = kf(2) - kf(1);
kmax = kf(i) - 0.5*dk*(tf(i+1) - tf(i-1))/(tf(i-1) - 2*tf(i) + tf(i+1));
tmax = taustar(kmax, P, nPhT, nBis);
fprintf('max tau*    = %.6f T  at kappa = %.2f\n', tmax, kmax);

% ---------------------------------------------------------------- the mesh
%   D is mapped on a mesh that FOLLOWS the threshold, tau = u tau*(kappa)
%   with u in (0,1], rather than on a rectangular grid in tau.  Two reasons.
%   The top edge of the shading is then tau*(kappa) itself, so the boundary
%   is smooth instead of a staircase cut cell by cell through a rectangular
%   grid; and u is clustered near 1, where D falls to zero as a square root
%   and a uniform grid is at its worst.  u_min = 0.002 puts the bottom row
%   below the plotted range for every column, so the shading runs off the
%   bottom axis and is clipped there.
umin = 0.002;
v    = linspace(0, 1, nU);
UG   = umin + (1-umin)*(1 - (1-v).^2);
Y    = UG(:) * ts;                       % nU x nK, tau at each mesh node
X    = repmat(kk, nU, 1);
D    = zeros(nU, nK);
xph  = (0:nPh-1)'/nPh;
for j = 1:nK
    Dinf = arcwidth(xph, gammab(kk(j), P, nPh) - P.ha);
    for i = 1:nU
        if     UG(i) >= 0.9995, D(i,j) = 0;         % on the threshold
        elseif UG(i) <  0.01,   D(i,j) = Dinf;      % step limit
        else,  D(i,j) = arcwidth(xph, ...
                        rend(2*pi*xph, kk(j), Y(i,j), P) - P.ha);
        end
    end
    fprintf('  mesh column %2d/%d  (kappa = %7.2f, D_inf = %.5f)\n', ...
            j, nK, kk(j), Dinf);
end

% the curve drawn on both panels, from the same data the mesh was built on
kc = exp(linspace(log(kk(1)), log(kk(end)), 600));
tc = exp(interp1(log(kk), log(ts), log(kc), 'pchip'));

save('fig_kappatau.mat', 'kk', 'ts', 'X', 'Y', 'D', 'kstar', 'kmax', 'tmax', 'kt_b');

% ==============================================================  plotting
% ------------------------------------------------------------- house style
%   Orange is the fatal arc throughout the paper, so the magnitude of D takes
%   a single-hue orange ramp and the threshold curve takes the categorical
%   orange; black is the closed form or analytic bound, grey the guides.
%   Filled circle = working point, filled down-triangle = a cutoff.
%   See FIGURE_STYLE.md.
ORANGE = [0.851 0.373 0.008];
GREY   = [0.5412 0.5412 0.5412];
BG     = [0.937 0.937 0.937];      % the no-tipping region
anchor = [255 245 235; 254 230 206; 253 208 162; 253 174 107; ...
          253 141  60; 217  95   2; 166  54   3; 127  39   4]/255;
cmap   = interp1(linspace(0,1,size(anchor,1)), anchor, linspace(0,1,256));

Dmax  = acos((P.Rb - P.ha)/P.a)/pi;        % ceiling, pi^-1 arccos g
twork = exp(interp1(log(kk), log(ts), log(P.kap), 'pchip'));

fig = figure('Units','inches','Position',[1 1 3.37 4.10], ...
             'Color','w','PaperPositionMode','auto');

% ------------------------------------------------------------------ panel a
axA = axes('Parent',fig,'Units','normalized','Position',[0.175 0.600 0.645 0.345]);
hold(axA,'on'); box(axA,'on');
set(axA,'XScale','log','YScale','log','Color',BG,'Layer','top');
xlim(axA,[27 640]); ylim(axA,[2e-5 3e-2]);
set(axA,'XTick',[30 50 100 200 400],'XTickLabel',{'30','50','100','200','400'});
set(axA,'YTick',[1e-4 1e-3 1e-2]);
colormap(axA, cmap); caxis(axA,[0 Dmax]);

% the filled map, with no contour lines
contourf(axA, X, Y, D, linspace(0, Dmax, 60), 'LineStyle','none');
set(axA,'XScale','log','YScale','log');           % contourf can reset these
xlim(axA,[27 640]); ylim(axA,[2e-5 3e-2]);

% the threshold, the wall, the bound, the working point
plot(axA, kc, tc, '-', 'Color',ORANGE, 'LineWidth',1.7);
plot(axA, [kstar kstar], [2e-5 3e-2], ':', 'Color',GREY, 'LineWidth',1.0);
plot(axA, kstar, 2e-5, 'v', 'Color',GREY, 'MarkerFaceColor',GREY, ...
     'MarkerSize',4, 'Clipping','off');
kh = [kstar*1.01 1200];
plot(axA, kh, kt_b./kh, '-.', 'Color','k', 'LineWidth',0.9);
plot(axA, P.kap, twork, 'o', 'Color','k','MarkerFaceColor','k','MarkerSize',4.5);

text(axA, 27.6, 1.2e-2, '$\kappa^{*}$', 'Interpreter','latex', ...
     'FontSize',7, 'Color',GREY, 'Rotation',90, 'VerticalAlignment','top');
text(axA, 74, 1.15e-2, '$\tau^{*}(\kappa)$', 'Interpreter','latex', ...
     'FontSize',7.6, 'Color',ORANGE, 'HorizontalAlignment','center');
text(axA, 340, 4.1e-3, '$\kappa\tau=0.627$', 'Interpreter','latex', ...
     'FontSize',6.8, 'Color','k', 'Rotation',-15, ...
     'HorizontalAlignment','center','VerticalAlignment','bottom');
text(axA, 230, 9e-5, 'TIPS', 'FontSize',7.5, 'Color','w', ...
     'FontWeight','bold', 'HorizontalAlignment','center');
text(axA, 300, 1.6e-2, 'no tipping', 'FontSize',7, 'Color',[0.29 0.29 0.29], ...
     'HorizontalAlignment','center');

xlabel(axA,'$\kappa$','Interpreter','latex','FontSize',7.6);
ylabel(axA,'$\tau/T$','Interpreter','latex','FontSize',7.6);
corner(axA,'(a)');
set(axA,'FontSize',6.8,'LineWidth',0.6,'TickDir','out');

cb = colorbar(axA);
set(cb,'Units','normalized','Position',[0.845 0.600 0.035 0.345], ...
       'FontSize',6.2,'LineWidth',0.5,'Ticks',0:0.05:0.20);
ylabel(cb,'$D$','Interpreter','latex','FontSize',7.6);
set(axA,'Position',[0.175 0.600 0.645 0.345]);    % the colorbar shrinks it

% ------------------------------------------------------------------ panel b
axB = axes('Parent',fig,'Units','normalized','Position',[0.175 0.085 0.645 0.300]);
hold(axB,'on'); box(axB,'off');
xlim(axB,[26 200]); ylim(axB,[0 0.0079]);

plot(axB, [kstar kstar], [0 0.0079], ':', 'Color',GREY, 'LineWidth',1.0);
plot(axB, kstar, 0, 'v', 'Color',GREY, 'MarkerFaceColor',GREY, ...
     'MarkerSize',4, 'Clipping','off');
plot(axB, kc, tc, '-', 'Color',ORANGE, 'LineWidth',1.6);
plot(axB, kmax, tmax, 'o', 'Color','k','MarkerFaceColor','k','MarkerSize',4.5);

plot(axB, [kmax+3 80], [tmax+2.5e-4 7.05e-3], '-', 'Color','k','LineWidth',0.55);
text(axB, 82, 7.1e-3, sprintf('$\\kappa=%.1f$', kmax), 'Interpreter','latex', ...
     'FontSize',7, 'Color','k');
text(axB, 32, 7.5e-4, sprintf('$\\kappa^{*}=%.2f$', kstar), 'Interpreter','latex', ...
     'FontSize',7, 'Color',[0.42 0.42 0.42]);
text(axB, 152, 4.6e-3, '$\tau^{*}\propto1/\kappa$', 'Interpreter','latex', ...
     'FontSize',7, 'Color',[0.29 0.29 0.29]);

xlabel(axB,'$\kappa$','Interpreter','latex','FontSize',7.6);
ylabel(axB,'$\tau^{*}/T$','Interpreter','latex','FontSize',7.6);
corner(axB,'(b)');
set(axB,'FontSize',6.8,'LineWidth',0.6,'TickDir','out','Layer','top');

% ----------------------------------------------------------------- export
if exist('exportgraphics','file')
    exportgraphics(fig,'fig_kappatau.pdf','ContentType','vector');
else
    set(fig,'PaperUnits','inches','PaperSize',[3.37 4.10], ...
            'PaperPosition',[0 0 3.37 4.10]);
    print(fig,'-dpdf','-painters','fig_kappatau.pdf');
end
fprintf('wrote fig_kappatau.pdf\n');
end

% =========================================================== local functions
function v = drift_rhs(t, r, th0, k, tau, P)
%DRIFT_RHS  The radial field during the drift, one component per phase.
s   = 0.5*(1 + tanh(t/tau));
R   = P.Rb + s*(P.Ra - P.Rb);
h   = P.hb + s*(P.ha - P.hb);
rho = R + P.a*cos(P.ell*(P.om*t + th0 - P.thc));
v   = k * r .* (r - h) .* (rho - r);
end

function npre = pre_periods(k, P)
%PRE_PERIODS  Burn-in long enough that exp(-mu_Gamma * pre) < 1e-17.
npre = max(1.5, 40/(k*P.Rb*(P.Rb - P.hb)));
end

function r = rend(th0, k, tau, P)
%REND  r at the end of the drift (s = 1 to ~1e-13), one value per phase.
th0  = th0(:);
t0   = -(P.L*tau + pre_periods(k,P)*2*pi/P.om);
t1   = +P.L*tau;
opts = odeset('RelTol',P.rtol,'AbsTol',P.atol, ...
              'JPattern',speye(numel(th0)));
[~, Y] = P.slv(@(t,y) drift_rhs(t, y, th0, k, tau, P), [t0 t1], ...
               P.Rb*ones(size(th0)), opts);
r = Y(end,:).';
end

function G = gammab(k, P, n)
%GAMMAB  The pre-change attracting cycle, sampled at n uniform phases.
th0  = 2*pi*(0:n-1)'/n;
t0   = -pre_periods(k,P)*2*pi/P.om;
opts = odeset('RelTol',P.rtol,'AbsTol',P.atol,'JPattern',speye(n));
f    = @(t,y) k * y .* (y - P.hb) .* ...
              (P.Rb + P.a*cos(P.ell*(P.om*t + th0 - P.thc)) - y);
[~, Y] = P.slv(f, [t0 0], P.Rb*ones(n,1), opts);
G = Y(end,:).';
end

function D = arcwidth(x, f)
%ARCWIDTH  Measure of {f < 0} on the periodic grid x in [0,1).
if all(f >= 0), D = 0; return, end
if all(f <  0), D = 1; return, end
n  = numel(f);
fn = f([2:n 1]);
xn = x([2:n 1]); xn(n) = xn(n) + 1;
dn = find(f >= 0 & fn <  0);            % entering the arc
up = find(f <  0 & fn >= 0);            % leaving it
rt = @(i) x(i) + (xn(i) - x(i)) .* f(i) ./ (f(i) - fn(i));
lo = sort(mod(rt(dn),1));  hi = sort(mod(rt(up),1));
D  = 0;
for q = 1:numel(lo)
    c = hi(hi > lo(q));
    if isempty(c), b = hi(1) + 1; else, b = c(1); end
    D = D + b - lo(q);
end
end

function ts = taustar(k, P, n, nit)
%TAUSTAR  Largest drift width that still tips, by bisection on the criterion
%   min over phase of (r_end - h_a) < 0.
th0 = 2*pi*(0:n-1)'/n;
if min(gammab(k, P, n) - P.ha) >= 0, ts = 0; return, end   % below kappa*
lo = 1e-6;  hi = 1/(k*P.Rb*(P.Rb - P.hb));                 % generous bracket
while min(rend(th0, k, hi, P) - P.ha) < 0, hi = 2*hi; end
for q = 1:nit
    mid = 0.5*(lo + hi);
    if min(rend(th0, k, mid, P) - P.ha) < 0, lo = mid; else, hi = mid; end
end
ts = 0.5*(lo + hi);
end

function corner(ax, s)
%CORNER  Panel letter, flush left above the axes.
title(ax, s, 'FontSize',8, 'FontWeight','normal', ...
      'HorizontalAlignment','left', 'Units','normalized', 'Position',[0 1.02 0]);
end
