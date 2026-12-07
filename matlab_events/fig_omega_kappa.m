function fig_omega_kappa(quick, fast)
%FIG_OMEGA_KAPPA  The sensitive-phase measure D over the (kappa, omega) plane.
%
%   fig_omega_kappa               full mesh, 48 x 40 = 1920 cells, each one
%                                 an independent continuation  (~9 min)
%   fig_omega_kappa(true)         coarse preview, 22 x 18 = 396 cells (110 s)
%   fig_omega_kappa(false, true)  fast: one continuation per mesh ROW, which
%                                 is exact because every row is a single
%                                 value of n (seconds)
%
%   Timings measured under Octave 8.4 with ode45; MATLAB's ode15s with the
%   analytic Jacobian supplied below is quicker.
%
%   The two-parameter version of Fig. 4.  That figure sweeps omega at fixed
%   kappa in panel (a) and kappa at fixed omega in panel (b); this one fills
%   the plane between them and colours it by
%
%       D = | { theta_0 in [0,1) : Gamma_b(theta_0) < Sigma_a = h_a } | ,
%
%   the measure of the sensitive phase set -- the fraction of phases at which
%   the change (R_b,h_b) -> (R_a,h_a) leaves the state below the new basin
%   boundary.  Model (2) of the draft, before the change:
%
%       rdot   = kappa r (r - h_b) (rho(t) - r),
%       rho(t) = R_b + a cos( ell (omega t + theta_0 - theta_c) ).
%
%   Gamma_b is continued by burning in from r = R_b, one ODE component per
%   phase, and sampled at t = 0.  Setting P.tau > 0 below replaces the
%   instantaneous change by the smooth drift of Eq. (6), exactly as in
%   fig_kappatau.m; P.tau = 0, the default, is Fig. 4's step limit.
%
%   WHAT THE FIGURE SHOWS.  thetadot = omega is constant, so the cylinder
%   reduction dr/dtheta = -(kappa/omega) r (r-h)(r-rho) carries both rates
%   only through their ratio: D is a function of n = omega/mu_Gamma alone,
%   with mu_Gamma = kappa R_b (R_b - h_b)  [Eq. (9)].  Every contour of D is
%   therefore a ray through the origin -- a straight line of unit slope on
%   these log-log axes.  The full path computes every cell separately and
%   prints the spread of D along each row, so the collapse is a measured
%   result of the figure and not an assumption inside it.  The upper-left
%   boundary of the coloured region is the cutoff n = n*: above it the
%   modulated cycle never reaches h_a, no phase tips at all, and both frozen
%   systems are still bistable.
%
%   Validated numbers, printed at run time (independent Python/LSODA twin at
%   rtol 1e-11, and this file end to end in GNU Octave 8.4 with ode45):
%
%       D_max = acos(g)/pi,  g = (R_b - h_a)/a = 0.8      = 0.204833
%       D(kappa = 60, omega = 2pi)                        = 0.177354
%                                           closed form     0.185444
%       kappa*(omega = 2pi)                               = 28.5763
%       n*                                                = 0.62821
%                                           closed form     0.75000
%       collapse: D(30,pi) = D(60,2pi) = D(120,4pi) to 5e-13
%       collapse over the 22 x 18 preview mesh: largest spread of D along
%           a row, kappa over a factor 34                 = 6.1e-11
%
%   Writes fig_omega_kappa.pdf and fig_omega_kappa.mat.  No toolboxes needed.
%
%   GNU Octave: its ode15s is an IDA wrapper that fails on this field.  Set
%   SOLVER = @ode45 below; results agree to five digits.  (Octave in a
%   headless container also has no graphics toolkit that prints this PDF --
%   the computation runs, the export does not.)
%
%   Style: FIGURE_STYLE.md.  Orange is the fatal arc throughout the paper, so
%   the magnitude of D takes a single-hue orange ramp and the cutoff takes the
%   categorical orange; black is the closed form, grey the guides, a filled
%   circle the working point and a filled down-triangle a cutoff.

if nargin < 1 || isempty(quick), quick = false; end
if nargin < 2 || isempty(fast),  fast  = false; end

SOLVER = @ode15s;      % MATLAB: stiff solver.  Octave: use @ode45.

% ---------------------------------------------------------------- parameters
P.Rb   = 1.00;   P.hb = 0.65;          % before the change
P.Ra   = 1.30;   P.ha = 0.92;          % after it
P.a    = 0.10;   P.thc = 0;   P.ell = 1;
P.kap0 = 60;     P.om0 = 2*pi;         % working point of Figs. 1-4 (T = 1)
P.tau  = 0;                            % 0 = step change (Fig. 4);
                                       % > 0 = smooth drift of Eq. (6), in
                                       % absolute time -- note T = 2pi/omega
                                       % varies across this plane, so a fixed
                                       % tau is NOT a fixed tau/T here
P.L    = 16;                           % drift window, +/- L tau
P.rtol = 1e-9;   P.atol = 1e-11;
P.slv  = SOLVER;

muG  = @(k) k*P.Rb*(P.Rb - P.hb);                 % Eq. (9)
g    = (P.Rb - P.ha)/P.a;                         % 0.8
Dmax = acos(g)/pi;                                % quasi-static ceiling
ncf  = sqrt((P.a/(P.Rb - P.ha))^2 - 1);           % closed-form cutoff, 3/4
Dcf  = @(n) acos(min(1, g*sqrt(1 + (P.ell*n).^2)))/pi;     % Eq. (20)

KLIM = [20 600];       % plotted range of kappa
OLIM = [ 1  30];       % plotted range of omega
KSTARLO = 10;  KSTARHI = 400;

if quick
    nK = 22;  nU = 18;  nPh = 256;
else
    nK = 48;  nU = 40;  nPh = 256;
end
nVer = 1024;           % phases used for the verification numbers

% ------------------------------------------------------------- the cutoff n*
%   Defined exactly as kappa* is in fig_kappatau.m: the stiffness at which the
%   trough of Gamma_b just touches the new boundary h_a.  Read at the working
%   frequency and converted to n, which is the quantity that is intrinsic.
kstar = fzero(@(k) trough(k, P.om0, P, nVer) - P.ha, [KSTARLO KSTARHI]);
nstar = P.om0/muG(kstar);
omstar = @(k) nstar*muG(k);                        % the cutoff ray
fprintf('kappa*(omega = 2pi) = %.4f\n', kstar);
fprintf('n*                  = %.5f   (closed form %.5f)\n', nstar, ncf);
fprintf('D_max               = %.6f\n', Dmax);

% ---------------------------------------------------------------- the mesh
%   D is mapped on a mesh that FOLLOWS the cutoff, omega = u omega*(kappa)
%   with u in (0,1], rather than on a rectangular grid in omega -- the same
%   device as fig_kappatau.m, for the same two reasons.  The top edge of the
%   shading is then the cutoff ray itself, so the boundary is smooth instead
%   of a staircase cut cell by cell; and u is clustered near 1, where D falls
%   to zero as a square root and a uniform grid is at its worst.  u_min puts
%   the bottom row below the plotted range in every column, and kappa runs
%   6% past both axis limits, so the shading is clipped by the box rather
%   than ending inside it.
%
%   One row of this mesh is one value of n = u n*, whatever kappa does along
%   it.  That is what makes the fast path exact and the row spread printed
%   below a real test.
umin = 0.004;
v    = linspace(0, 1, nU);
uu   = umin + (1-umin)*(1 - (1-v).^2);
kk   = exp(linspace(log(KLIM(1)/1.06), log(KLIM(2)*1.06), nK));
X    = repmat(kk, nU, 1);
Y    = uu(:) * omstar(kk);
D    = zeros(nU, nK);
xph  = (0:nPh-1)'/nPh;

if fast
    if P.tau > 0
        error('fig_omega_kappa:fastDrift', ...
             ['A finite drift width introduces a third time scale, so D is ' ...
              'no longer a function of kappa/omega alone.  Run the full ' ...
              'mesh when P.tau > 0.']);
    end
    for i = 1:nU
        if uu(i) >= 0.9995
            D(i,:) = 0;                                   % on the cutoff
        else
            D(i,:) = Dcell(P.kap0, uu(i)*omstar(P.kap0), P, nPh, xph);
        end
        fprintf('  row %2d/%d   n = %.5f   D = %.6f\n', ...
                i, nU, uu(i)*nstar, D(i,1));
    end
else
    for j = 1:nK
        for i = 1:nU
            if uu(i) >= 0.9995
                D(i,j) = 0;                               % on the cutoff
            else
                D(i,j) = Dcell(kk(j), Y(i,j), P, nPh, xph);
            end
        end
        fprintf('  mesh column %2d/%d   (kappa = %7.2f, D at the bottom row = %.6f)\n', ...
                j, nK, kk(j), D(1,j));
    end
    rowspread = max(max(D,[],2) - min(D,[],2));
    fprintf(['collapse over the mesh: largest spread of D along a row ' ...
             '(n fixed, kappa over a factor %.0f) = %.2e\n'], ...
            kk(end)/kk(1), rowspread);
end

save('fig_omega_kappa.mat', 'X', 'Y', 'D', 'kk', 'uu', ...
     'kstar', 'nstar', 'Dmax', 'ncf', 'P');

% ============================================================= verification
%   Three points on one ray, the working point against Eq. (20), and the
%   ceiling.  Cheap, and it is the whole claim of the figure.
d1 = Dcell(P.kap0,   P.om0,   P, nVer);
d2 = Dcell(2*P.kap0, 2*P.om0, P, nVer);
d3 = Dcell(P.kap0/2, P.om0/2, P, nVer);
fprintf('D(%g, 2pi)  = %.6f   closed form %.6f   (n = %.5f)\n', ...
        P.kap0, d1, Dcf(P.om0/muG(P.kap0)), P.om0/muG(P.kap0));
fprintf('collapse on one ray: spread %.2e over kappa = %g, %g, %g\n', ...
        max([d1 d2 d3]) - min([d1 d2 d3]), P.kap0/2, P.kap0, 2*P.kap0);

% ================================================================ plotting
ORANGE = [0.851 0.373 0.008];          % the fatal arc / the cutoff
GREY   = [0.5412 0.5412 0.5412];       % guides
BG     = [0.937 0.937 0.937];          % the no-tipping region
anchor = [255 245 235; 254 230 206; 253 208 162; 253 174 107; ...
          253 141  60; 217  95   2; 166  54   3; 127  39   4]/255;
cmap   = interp1(linspace(0,1,size(anchor,1)), anchor, linspace(0,1,256));

AXBOX = [0.155 0.165 0.665 0.775];     % axes, normalized
FIGWH = [3.37 2.85];                   % single column, inches
%   A contour of D has unit slope on log-log axes; this is its angle on the
%   page, so the labels along it stay parallel if the box is ever resized.
SLOPE = atand( (AXBOX(4)*FIGWH(2)/diff(log10(OLIM))) / ...
               (AXBOX(3)*FIGWH(1)/diff(log10(KLIM))) );

fig = figure('Units','inches','Position',[1 1 FIGWH], ...
             'Color','w','PaperPositionMode','auto');
ax  = axes('Parent',fig,'Units','normalized','Position',AXBOX);
hold(ax,'on'); box(ax,'on');
set(ax,'XScale','log','YScale','log','Color',BG,'Layer','top');
xlim(ax,KLIM); ylim(ax,OLIM);
colormap(ax, cmap); caxis(ax,[0 Dmax]);

contourf(ax, X, Y, D, linspace(0, Dmax, 60), 'LineStyle','none');
set(ax,'XScale','log','YScale','log');      % contourf can reset these
xlim(ax,KLIM); ylim(ax,OLIM);
set(ax,'XTick',[20 50 100 200 500], ...
       'XTickLabel',{'20','50','100','200','500'});
set(ax,'YTick',[1 2 5 10 20 30], ...
       'YTickLabel',{'1','2','5','10','20','30'});

% the contours of D: rays of unit slope, drawn from the same mesh
contour(ax, X, Y, D, 0.05:0.05:0.20, ':', 'LineColor',GREY, 'LineWidth',0.6);

% the two sweeps of Fig. 4, as guides crossing at the working point
plot(ax, [P.kap0 P.kap0], OLIM, ':', 'Color',GREY, 'LineWidth',1.0);
plot(ax, KLIM, [P.om0 P.om0], ':', 'Color',GREY, 'LineWidth',1.0);

% the cutoff, continued and closed form
kc = exp(linspace(log(KLIM(1)/1.1), log(KLIM(2)*1.1), 400));
plot(ax, kc, omstar(kc), '-',  'Color',ORANGE, 'LineWidth',1.7);
plot(ax, kc, ncf*muG(kc), '-.', 'Color','k',    'LineWidth',0.9);

% the cutoff at the working frequency, and the working point itself
plot(ax, kstar,  P.om0, 'v', 'Color',GREY, 'MarkerFaceColor',GREY, ...
     'MarkerSize',4.5);
plot(ax, P.kap0, P.om0, 'o', 'Color','k',  'MarkerFaceColor','k', ...
     'MarkerSize',4.5);

text(ax, 22, 23, 'no tipping', 'FontSize',7, 'Color',[0.29 0.29 0.29]);
text(ax, 300, 1.35, 'TIPS', 'FontSize',7.5, 'Color','w', ...
     'FontWeight','bold', 'HorizontalAlignment','center');
text(ax, 27, 9.6, '$n=n^{*}$', 'Interpreter','latex', 'FontSize',7.2, ...
     'Color',ORANGE, 'Rotation',SLOPE, 'HorizontalAlignment','center');
text(ax, 62, 17.5, '4(a)', 'FontSize',6.4, 'Color',GREY, ...
     'Rotation',90, 'VerticalAlignment','bottom');
text(ax, 20.6, 7.1, '4(b)', 'FontSize',6.4, 'Color',GREY);

xlabel(ax,'$\kappa$','Interpreter','latex','FontSize',8);
ylabel(ax,'$\omega$','Interpreter','latex','FontSize',8);
set(ax,'FontSize',6.8,'LineWidth',0.6,'TickDir','out');

cb = colorbar(ax);
set(cb,'Units','normalized','Position',[0.845 AXBOX(2) 0.035 AXBOX(4)], ...
       'FontSize',6.2,'LineWidth',0.5);
try                                        % Octave's colorbar is a plain
    set(cb,'Ticks',0:0.05:0.20);           % axes and has no Ticks property
catch
    set(cb,'YTick',0:0.05:0.20);
end
ylabel(cb,'$D$','Interpreter','latex','FontSize',8);
set(ax,'Position',AXBOX);                 % the colorbar shrinks it

% ----------------------------------------------------------------- export
if exist('exportgraphics','file')
    exportgraphics(fig,'fig_omega_kappa.pdf','ContentType','vector');
else
    set(fig,'PaperUnits','inches','PaperSize',FIGWH, ...
            'PaperPosition',[0 0 FIGWH]);
    print(fig,'-dpdf','-painters','fig_omega_kappa.pdf');
end
fprintf('wrote fig_omega_kappa.pdf\n');
end

% =========================================================== local functions
function D = Dcell(k, om, P, n, xph)
%DCELL  The sensitive-phase measure at one point of the plane.
if nargin < 5, xph = (0:n-1)'/n; end
if P.tau <= 0
    r = gammab(k, om, P, n);                 % instantaneous change (Fig. 4)
else
    r = rend(2*pi*xph, k, om, P);            % smooth drift, Eq. (6)
end
D = arcwidth(xph, r - P.ha);
end

function m = trough(k, om, P, n)
%TROUGH  The deepest point reached, over all phases.  Defines the cutoff.
if P.tau <= 0
    m = min(gammab(k, om, P, n));
else
    m = min(rend(2*pi*(0:n-1)'/n, k, om, P));
end
end

function G = gammab(k, om, P, n)
%GAMMAB  The pre-change attracting cycle, sampled at n uniform phases.
th0  = 2*pi*(0:n-1)'/n;
tb   = burnin(k, om, P);
rhs  = @(t,y) k * y .* (y - P.hb) .* (rhob(t,th0,om,P) - y);
jac  = @(t,y) spdiags(k*((2*y - P.hb).*(rhob(t,th0,om,P) - y) ...
                         - y.*(y - P.hb)), 0, n, n);
opts = odeset('RelTol',P.rtol,'AbsTol',P.atol,'Jacobian',jac);
[~, Y] = P.slv(rhs, [-tb 0], P.Rb*ones(n,1), opts);
G = Y(end,:).';
end

function r = rend(th0, k, om, P)
%REND  r at the end of the drift (s = 1 to ~1e-13), one value per phase.
%   Once s = 1 the boundary is again the exact circle h_a, so by order
%   preservation the phase tips if and only if r < h_a there.
th0  = th0(:);
n    = numel(th0);
t0   = -(P.L*P.tau + burnin(k, om, P));
t1   = +P.L*P.tau;
rhs  = @(t,y) k * y .* (y - hcur(t,P)) .* (rhod(t,th0,om,P) - y);
jac  = @(t,y) spdiags(k*((2*y - hcur(t,P)).*(rhod(t,th0,om,P) - y) ...
                         - y.*(y - hcur(t,P))), 0, n, n);
opts = odeset('RelTol',P.rtol,'AbsTol',P.atol,'Jacobian',jac);
[~, Y] = P.slv(rhs, [t0 t1], P.Rb*ones(n,1), opts);
r = Y(end,:).';
end

function r = rhob(t, th0, om, P)
%RHOB  The modulated nullcline before the change.
r = P.Rb + P.a*cos(P.ell*(om*t + th0 - P.thc));
end

function r = rhod(t, th0, om, P)
%RHOD  The modulated nullcline during the drift of Eq. (6).
s = 0.5*(1 + tanh(t/P.tau));
r = P.Rb + s*(P.Ra - P.Rb) + P.a*cos(P.ell*(om*t + th0 - P.thc));
end

function h = hcur(t, P)
%HCUR  The basin boundary during the drift.
s = 0.5*(1 + tanh(t/P.tau));
h = P.hb + s*(P.ha - P.hb);
end

function tb = burnin(k, om, P)
%BURNIN  Long enough that exp(-mu_Gamma tb) < 1e-13.
%   The amplitude is scalar and the state starts at r = R_b, within a of the
%   cycle, so the approach is a clean exponential at the Floquet rate of
%   Eq. (9) -- in TIME, not in revolutions.  Which point of the cycle is
%   reached at t = 0 is set by theta_0, not by where the integration starts,
%   so no whole-revolution floor is needed, and imposing one would make the
%   quasi-static corner (omega -> 0, where T is enormous) 30 times dearer for
%   nothing: checked against a 2T floor, the two agree to 3e-10 at omega as
%   low as 0.017 and to 5e-13 everywhere else.
%   fig_kappatau.m counts the same burn-in in periods because omega = 2pi is
%   fixed there and T = 1; here omega is an axis, so it must be in time.
tb = 30/(k*P.Rb*(P.Rb - P.hb));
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
