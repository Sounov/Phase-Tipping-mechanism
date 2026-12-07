function fig_tipping_phase(quick)
%FIG_TIPPING_PHASE  The sensitive (tipping) phases in the (omega, theta) plane,
%                   at fixed stiffness kappa and lobe number ell.
%
%   fig_tipping_phase        full resolution: 150 columns in omega, ~2 min
%   fig_tipping_phase(true)  coarse preview:   40 columns,        ~20 s
%
%   Draws the set of phases on the pre-change attractor Gamma_b that lie below
%   the post-change boundary Sigma_a = h_a -- the fatal arc of Eq. (13) -- as a
%   function of the rotation rate omega, with kappa, ell and the two frozen
%   configurations held fixed.  The region is the narrow-drift limit: it is the
%   largest fatal arc any drift between the same endpoints can produce, so the
%   tongue below bounds every protocol.
%
%   Model (Eq. 2), on the cylinder:
%
%       dr/dtheta = -(kappa/omega) r (r - h)(r - rho(theta)),
%       rho(theta) = R + a cos[ell (theta - theta_c)].
%
%   A phase tips iff Gamma_b(theta) < h_a.  To leading order in a/R,
%   Gamma_b = R_b + a A_G cos[ell(theta - theta_c) - phi_G], so the condition is
%   cos psi < -X with psi = ell(theta - theta_c) - phi_G and
%
%       X(omega) = g sqrt(1 + (ell n)^2),   g = (R_b - h_a)/a,   n = omega/mu_G,
%
%   giving ell intervals centred on the troughs of Gamma_b,
%
%       theta_pm = theta_c + [pi + phi_G(omega) +- acos X(omega)]/ell,
%
%   each of half-width acos(X)/ell.  Two features follow, and both are visible:
%   the tongue is widest at omega -> 0, where it spans 2 acos(g)/ell and D
%   attains its ceiling acos(g)/pi; and it CLOSES at a finite cutoff omega*,
%   where X = 1, rather than thinning away.  Past omega* no phase tips at all,
%   with both frozen systems still bistable.  The spine rises with omega because
%   the lag phi_G carries the trough of Gamma_b away from the trough of its
%   nullcline, from 0 towards pi/2 (pi/(2 ell) in theta).
%
%   Filled orange: the true region, from the numerically continued cycle.
%   Dotted black: the leading-order boundary above.  The closed form is
%   systematically wide and places the cutoff too far out, both errors in the
%   safe direction for a claim that fast oscillators are protected.
%
%   Writes fig_tipping_phase.pdf, and fig_tipping_phase.csv if DUMP is true.
%   No toolboxes required.
%
%   Expected output (kappa = 60, ell = 1, a = 0.10, (R,h): (1.00,0.65) ->
%   (1.30,0.92), so g = 0.80, mu_G = 21, validated against an independent
%   Python/LSODA continuation):
%       cutoff            omega* = 13.1924  (ell n* = 0.62821)
%       closed form       omega* = 15.7500  (ell n* = 0.75)
%       width at omega->0  D = 0.204833 = acos(g)/pi, both
%       at the working point omega = 2 pi:  D = 0.17739 true, 0.18544 closed form
%
%   GNU Octave: its ode15s is an IDA wrapper that fails on this problem.
%   Set SOLVER = @ode45 below; results agree to five digits.

if nargin < 1, quick = false; end

SOLVER = @ode15s;      % MATLAB: stiff solver.  Octave: use @ode45.
DUMP   = false;        % also write the boundary arrays to .csv

% ---------------------------------------------------------------- parameters
P.kap = 60;        % stiffness, held fixed
P.ell = 1;         % lobes of the nullcline, held fixed
P.R   = 1.00;      % pre-change mean radius   R_b
P.h   = 0.65;      % pre-change boundary      h_b
P.a   = 0.10;      % modulation amplitude
P.thc = 0;         % phase of the deepest point of rho
P.ha  = 0.92;      % POST-change boundary     h_a  = Sigma_a
P.slv = SOLVER;

muG = P.kap*P.R*(P.R - P.h);          % Eq. (9):  mu_Gamma = kappa R_b (R_b-h_b)
g   = (P.R - P.ha)/P.a;               % the one geometric group
omW = 2*pi;                           % working point of Figs. 1-2

% ------------------------------------------------------- the two cutoffs
% true: the rate at which the trough of the continued cycle just touches h_a
omC = fzero(@(om) troughG(om, P) - P.ha, [0.5 40]);
omF = muG*sqrt(1/g^2 - 1)/P.ell;      % closed form, (ell n)* = sqrt(1/g^2-1)

fprintf('cutoff       omega* = %.4f   (ell n* = %.5f)\n', omC, omC*P.ell/muG);
fprintf('closed form  omega* = %.4f   (ell n* = %.5f)\n', omF, omF*P.ell/muG);

% ------------------------------------- the true region, column by column in om
if quick, nLo = 26; nHi = 16; N = 4001; else, nLo = 95; nHi = 58; N = 12001; end

% grid: linear over the body, clustered toward omega* where the tongue closes
% as a square root and a uniform grid would cut the nose off square
lo = linspace(0.02*omC, 0.90*omC, nLo);
s  = linspace(0, 1, nHi); s(end) = [];
hi = omC - 0.10*omC*(1-s).^2;
om = unique([lo, hi, omC*(1-1e-6)]);

tLo = zeros(size(om)); tHi = zeros(size(om));
for j = 1:numel(om)
    [th, r] = cycleG(om(j), P, N);
    [tLo(j), tHi(j)] = crossings(th, r, P.ha);
end

% close the tongue onto its nose so the patch has no open end
thNose = 0.5*(tLo(end) + tHi(end));
om  = [om,  omC];       %#ok<AGROW>
tLo = [tLo, thNose];    %#ok<AGROW>
tHi = [tHi, thNose];    %#ok<AGROW>

% extend to omega = 0 by the quasi-static limit, where the cycle is its own
% nullcline: Gamma = rho, so the crossings are exactly acos(g)/ell either side
% of the deepest phase
om  = [0, om];                                          %#ok<AGROW>
tLo = [P.thc + (pi - acos(g))/P.ell, tLo];              %#ok<AGROW>
tHi = [P.thc + (pi + acos(g))/P.ell, tHi];              %#ok<AGROW>

D0 = (tHi(1) - tLo(1))*P.ell/(2*pi);
fprintf('width at omega -> 0 :  D = %.6f   (acos(g)/pi = %.6f)\n', ...
        D0, acos(g)/pi);
[~, jw] = min(abs(om - omW));
fprintf('at omega = %.4f     :  D = %.5f true, %.5f closed form\n', ...
        om(jw), (tHi(jw)-tLo(jw))*P.ell/(2*pi), ...
        acos(min(g*sqrt(1 + (P.ell*omW/muG)^2), 1))/pi);

% --------------------------------------------------------- closed form, to omF
omA = linspace(0, omF, 2000);
nA  = P.ell*omA/muG;
XA  = min(g*sqrt(1 + nA.^2), 1);
phA = atan(nA);
aLo = P.thc + (pi + phA - acos(XA))/P.ell;
aHi = P.thc + (pi + phA + acos(XA))/P.ell;

if DUMP
    M = [om(:), tLo(:), tHi(:)];
    writematrix_compat('fig_tipping_phase.csv', M);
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

XLIM = [0 2*omC];
YLIM = [0 1];

fig = figure('Units','inches','Position',[1 1 3.33 2.42], ...
             'Color','w','PaperPositionMode','auto');
ax  = axes('Parent',fig,'Units','normalized','Position',[0.145 0.185 0.825 0.760]);
hold(ax,'on'); box(ax,'on');
xlim(ax,XLIM); ylim(ax,YLIM);
set(ax,'YTick',0:0.25:1,'FontSize',6.8,'LineWidth',0.6, ...
       'TickDir','out','Layer','top');

% ell copies, one per lobe of the nullcline
for q = 0:P.ell-1
    sh = 2*pi*q/P.ell;
    xv = [om, fliplr(om)];
    yv = [(tHi + sh), fliplr(tLo + sh)]/(2*pi);
    yv = mod(yv, 1);                       % phases live on the circle
    hP = patch(ax, xv, yv, TINT, 'EdgeColor',ORNG, 'LineWidth',1.2);
    hC = plot(ax, omA, mod((aLo + sh)/(2*pi), 1), ':', 'Color','k', ...
              'LineWidth',1.1);
    plot(ax, omA, mod((aHi + sh)/(2*pi), 1), ':', 'Color','k', ...
         'LineWidth',1.1, 'HandleVisibility','off');
end

% guides: the working point of Figs. 1-2, and the two cutoffs
plot(ax, [omW omW], YLIM, '-', 'Color',GREY, 'LineWidth',0.6, ...
     'HandleVisibility','off');
text(ax, omW+0.25, 0.012, 'Fig. 1', 'FontSize',6.2, 'Color',GREY, ...
     'Rotation',90, 'VerticalAlignment','bottom');
plot(ax, omC, 0, 'v', 'Color',ORNG, 'MarkerFaceColor',ORNG, ...
     'MarkerSize',4, 'Clipping','off', 'HandleVisibility','off');
plot(ax, omF, 0, 'v', 'Color','k', 'MarkerFaceColor','k', ...
     'MarkerSize',4, 'Clipping','off', 'HandleVisibility','off');
text(ax, omC, 0.045, '$\omega^{*}$', 'Interpreter','latex', ...
     'FontSize',7.2, 'Color',ORNG, 'HorizontalAlignment','center', ...
     'VerticalAlignment','bottom');

% the label rides the spine of the tongue, which the lag carries upward
xlab = 0.34*omC;
ylab = interp1(om, 0.5*(tLo + tHi), xlab)/(2*pi);
text(ax, xlab, ylab, 'tipping phases', ...
     'FontSize',7.2, 'Color',ORNG, 'HorizontalAlignment','center', ...
     'VerticalAlignment','middle');
text(ax, 1.42*omC, 0.5, 'no phase tips', ...
     'FontSize',7.2, 'Color',GREY, 'HorizontalAlignment','center', ...
     'VerticalAlignment','middle');

% what is held fixed
text(ax, 0.985, 0.972, sprintf('$\\kappa=%g$, $\\ell=%d$', P.kap, P.ell), ...
     'Interpreter','latex', 'FontSize',6.8, 'Units','normalized', ...
     'HorizontalAlignment','right', 'VerticalAlignment','top');

xlabel(ax,'$\omega$','Interpreter','latex','FontSize',7.6);
ylabel(ax,'$\theta/2\pi$','Interpreter','latex','FontSize',7.6);

lg = legend(ax, [hP hC], {'continued cycle','closed form'}, ...
            'FontSize',6.3, 'Location','southeast');
set(lg,'Box','off');
try, lg.ItemTokenSize = [12 6]; catch, end %#ok<CTCH>

% ----------------------------------------------------------------- export
if exist('exportgraphics','file')
    exportgraphics(fig,'fig_tipping_phase.pdf','ContentType','vector');
else
    set(fig,'PaperUnits','inches','PaperSize',[3.33 2.42], ...
            'PaperPosition',[0 0 3.33 2.42]);
    print(fig,'-dpdf','-painters','fig_tipping_phase.pdf');
end
fprintf('wrote fig_tipping_phase.pdf\n');
end

% =========================================================== local functions
function [th, r] = cycleG(om, P, N)
%CYCLEG  One period of the attracting cycle Gamma_b, after a burn-in.
%   The nullcline has period 2*pi/ell in theta, and so does the cycle.  The
%   period is started at theta_c, the shallowest phase, which puts the trough
%   at its centre and keeps both crossings of h_a strictly interior.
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
