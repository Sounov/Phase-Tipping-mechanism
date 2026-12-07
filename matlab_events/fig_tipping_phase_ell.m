function fig_tipping_phase_ell(quick)
%FIG_TIPPING_PHASE_ELL  The sensitive (tipping) phases against the harmonic
%                       number ell, at fixed stiffness kappa and rotation rate
%                       omega.
%
%   fig_tipping_phase_ell        full resolution, ~40 s
%   fig_tipping_phase_ell(true)  coarse preview,  ~10 s
%
%   Companion to FIG_TIPPING_PHASE (the omega axis) and
%   FIG_TIPPING_PHASE_KAPPA (the stiffness axis).  Same region, same
%   narrow-drift limit, swept along the number of lobes of the nullcline.
%
%   Model (Eq. 2), on the cylinder:
%
%       dr/dtheta = -(kappa/omega) r (r - h)(r - rho(theta)),
%       rho(theta) = R + a cos[ell (theta - theta_c)],   ell in N.
%
%   **ell is an integer**, because rho must close on the circle, so the region
%   is a set of columns rather than a tongue, and this is the one axis of the
%   three that is genuinely discrete.  At each ell the sensitive set is ell
%   congruent bands, centred on the ell troughs of Gamma_b,
%
%       theta_pm = theta_c + [pi + phi_G +- acos X + 2 pi q]/ell,
%       q = 0 ... ell-1,    X = g sqrt(1 + (ell n)^2),    n = omega/mu_G,
%
%   each of half-width acos(X)/ell.  So raising ell does two things at once:
%   it MULTIPLIES the bands and NARROWS each one, and the two cancel exactly in
%   the total measure, which stays D = acos(X)/pi.  The number of ways to tip
%   grows; the chance of tipping does not.  What is left is the attenuation:
%   the drive is ell omega against the one corner frequency mu_G, so ell enters
%   only through the group ell n, and a given multiple of ell costs exactly
%   what the same multiple of omega costs.
%
%   Hence the cutoff is inherited from the omega axis, ell* = (ell n)*/n, and
%   it is NOT generally an integer: it says which harmonics survive, not where
%   a boundary lies.  At the working point only ell = 1 and 2 tip at all.
%
%   Filled orange: the true bands, from the numerically continued cycle.
%   Dotted black: the leading-order band edges.
%
%   Writes fig_tipping_phase_ell.pdf, and .csv if DUMP is true.
%   No toolboxes required.
%
%   Expected output (kappa = 60, omega = 2 pi, a = 0.10, (R,h): (1.00,0.65) ->
%   (1.30,0.92), so g = 0.80, n = 0.299199, validated against an independent
%   Python/LSODA continuation):
%       ell = 1 :  ell n = 0.2992,  D = 0.17736  (closed form 0.18544)
%       ell = 2 :  ell n = 0.5984,  D = 0.05830  (closed form 0.11780)
%       ell > 2 :  no phase tips
%       cutoff      ell* = 2.0996   (ell n* = 0.62821)
%       closed form ell* = 2.5067   (ell n* = 0.75)
%   The closed form is at its worst here: at ell = 2 the cycle is close to
%   tangency with h_a, where Eq. (17) overstates D roughly twofold.
%
%   GNU Octave: its ode15s is an IDA wrapper that fails on this problem.
%   Set SOLVER = @ode45 below; results agree to five digits.

if nargin < 1, quick = false; end

SOLVER = @ode15s;      % MATLAB: stiff solver.  Octave: use @ode45.
DUMP   = false;        % also write the band edges to .csv

% ---------------------------------------------------------------- parameters
P.kap = 60;        % stiffness, held fixed
P.om  = 2*pi;      % rotation rate, held fixed
P.R   = 1.00;      % pre-change mean radius   R_b
P.h   = 0.65;      % pre-change boundary      h_b
P.a   = 0.10;      % modulation amplitude
P.thc = 0;         % phase of the deepest point of rho
P.ha  = 0.92;      % POST-change boundary     h_a  = Sigma_a
P.slv = SOLVER;

g    = (P.R - P.ha)/P.a;                  % the one geometric group
muG  = P.kap*P.R*(P.R - P.h);             % Eq. (9)
n    = P.om/muG;                          % n = omega/mu_Gamma, fixed here
L    = 6;                                 % harmonics drawn
N    = 12001; if quick, N = 4001; end

% ------------------------------------------------------- the two cutoffs
% Only the group ell n enters: substituting psi = ell theta in the cylinder
% equation leaves kappa/(ell omega).  So the cutoff in ell is the cutoff in
% omega divided by n, found once at ell = 1 by varying omega.
Q = P; Q.ell = 1;
lnC  = fzero(@(om) troughG(om, Q) - P.ha, [0.5 40])/muG;   % (ell n)*, continued
lnF  = sqrt(1/g^2 - 1);                                    % (ell n)*, closed form
ellC = lnC/n;
ellF = lnF/n;

% ---------------------------------------------- the bands, harmonic by harmonic
B = struct('ell',{},'tLo',{},'tHi',{},'D',{},'Dcf',{},'ln',{});
for L_ = 1:L
    Q = P; Q.ell = L_;
    [th, r] = cycleG(P.om, Q, N);
    [tLo, tHi] = crossings(th, r, P.ha);
    D   = (tHi - tLo)*L_/(2*pi);                % ell bands of this width each
    X   = min(g*sqrt(1 + (L_*n)^2), 1);
    Dcf = acos(X)/pi;
    B(L_).ell = L_;  B(L_).tLo = tLo;  B(L_).tHi = tHi;
    B(L_).D = D;     B(L_).Dcf = Dcf;  B(L_).ln = L_*n;
    if D > 0
        fprintf('ell = %d :  ell n = %.4f,  D = %.5f  (closed form %.5f)\n', ...
                L_, L_*n, D, Dcf);
    else
        fprintf('ell = %d :  ell n = %.4f,  no phase tips  (closed form %.5f)\n', ...
                L_, L_*n, Dcf);
    end
end
fprintf('cutoff       ell* = %.4f   (ell n* = %.5f)\n', ellC, lnC);
fprintf('closed form  ell* = %.4f   (ell n* = %.5f)\n', ellF, lnF);

if DUMP
    M = zeros(0,4);
    for L_ = 1:L
        for q = 0:L_-1
            sh = 2*pi*q/L_;
            if B(L_).D > 0
                M(end+1,:) = [L_, q, mod((B(L_).tLo+sh)/(2*pi),1), ...
                                     mod((B(L_).tHi+sh)/(2*pi),1)]; %#ok<AGROW>
            end
        end
    end
    writematrix_compat('fig_tipping_phase_ell.csv', M);
end

% ==============================================================  plotting
% ------------------------------------------------------------- house style
ORNG = [0.8510 0.3725 0.0078];   % #d95f02  the fatal arc
TINT = [0.9922 0.8549 0.6902];   % #fddab0  the same hue, opaque wash
GREY = [0.5412 0.5412 0.5412];   % guides

W    = 0.22;                     % half-width of a column, in units of ell
XLIM = [0.4 L+0.6];
YLIM = [0 1];

fig = figure('Units','inches','Position',[1 1 3.33 2.42], ...
             'Color','w','PaperPositionMode','auto');
ax  = axes('Parent',fig,'Units','normalized','Position',[0.145 0.185 0.825 0.760]);
hold(ax,'on'); box(ax,'on');
xlim(ax,XLIM); ylim(ax,YLIM);
set(ax,'XTick',1:L,'YTick',0:0.25:1,'FontSize',6.8,'LineWidth',0.6, ...
       'TickDir','out','Layer','top');

hP = []; hC = [];
for L_ = 1:L
    X   = min(g*sqrt(1 + (L_*n)^2), 1);
    phi = atan(L_*n);
    for q = 0:L_-1
        sh = 2*pi*q/L_;

        % the closed-form band edges, drawn a little wider than the column.
        % Past the closed-form cutoff X saturates at 1 and the two edges
        % collapse onto the trough: there is no band there, so draw nothing
        % rather than a pair of coincident lines through an empty column.
        if X < 1
            for sg = [-1 1]
                % sh is already a shift in theta, so it is added OUTSIDE the
                % division by ell, exactly as tLo + sh is for the true band
                yc = mod((P.thc + (pi + phi + sg*acos(X))/L_ + sh)/(2*pi), 1);
                hh = plot(ax, L_ + [-W-0.07 W+0.07], [yc yc], ':', ...
                          'Color','k', 'LineWidth',1.1);
                if isempty(hC), hC = hh; end
            end
        end

        if B(L_).D <= 0, continue, end
        y1 = mod((B(L_).tLo + sh)/(2*pi), 1);
        y2 = mod((B(L_).tHi + sh)/(2*pi), 1);
        hh = patch(ax, L_ + [-W W W -W], [y1 y1 y2 y2], TINT, ...
                   'EdgeColor',ORNG, 'LineWidth',1.2);
        if isempty(hP), hP = hh; end
    end

    % the total measure of this column, as a row of labels along the top
    if B(L_).D > 0
        text(ax, L_, 0.93, sprintf('$D\!=\!%.3f$', B(L_).D), ...
             'Interpreter','latex', 'FontSize',6.2, 'Color',ORNG, ...
             'HorizontalAlignment','center', 'VerticalAlignment','middle');
    end
end

% the two cutoffs
plot(ax, ellC, 0, 'v', 'Color',ORNG, 'MarkerFaceColor',ORNG, ...
     'MarkerSize',4, 'Clipping','off', 'HandleVisibility','off');
plot(ax, ellF, 0, 'v', 'Color','k', 'MarkerFaceColor','k', ...
     'MarkerSize',4, 'Clipping','off', 'HandleVisibility','off');
text(ax, ellC-0.06, 0.045, '$\ell^{*}$', 'Interpreter','latex', ...
     'FontSize',7.2, 'Color',ORNG, 'HorizontalAlignment','right', ...
     'VerticalAlignment','bottom');

text(ax, 0.5*(ellC + L + 0.6), 0.5, 'no phase tips', ...
     'FontSize',7.2, 'Color',GREY, 'HorizontalAlignment','center', ...
     'VerticalAlignment','middle');

% what is held fixed
text(ax, 0.985, 0.045, sprintf('$\\kappa=%g$, $\\omega=2\\pi$', P.kap), ...
     'Interpreter','latex', 'FontSize',6.8, 'Units','normalized', ...
     'HorizontalAlignment','right', 'VerticalAlignment','bottom');

xlabel(ax,'$\ell$','Interpreter','latex','FontSize',7.6);
ylabel(ax,'$\theta/2\pi$','Interpreter','latex','FontSize',7.6);

lg = legend(ax, [hP hC], {'continued cycle','closed form'}, ...
            'FontSize',6.3, 'Location','northeast');
set(lg,'Box','off');
try, lg.ItemTokenSize = [12 6]; catch, end %#ok<CTCH>

% ----------------------------------------------------------------- export
if exist('exportgraphics','file')
    exportgraphics(fig,'fig_tipping_phase_ell.pdf','ContentType','vector');
else
    set(fig,'PaperUnits','inches','PaperSize',[3.33 2.42], ...
            'PaperPosition',[0 0 3.33 2.42]);
    print(fig,'-dpdf','-painters','fig_tipping_phase_ell.pdf');
end
fprintf('wrote fig_tipping_phase_ell.pdf\n');
end

% =========================================================== local functions
function [th, r] = cycleG(om, P, N)
%CYCLEG  One period of the attracting cycle Gamma_b, after a burn-in.
%   The nullcline has period 2*pi/ell in theta, and so does the cycle.  The
%   period is started at theta_c, the shallowest phase, which puts the trough
%   at its centre and keeps both crossings of h_a strictly interior.  The
%   contraction per period is exp(-2*pi/(ell n)), so five periods clear the
%   transient even at the slackest harmonic drawn.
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
%   The two crossings are returned in order.  If the cycle does not reach h_a
%   the band is empty and both are set to its trough.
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
%WRITEMATRIX_COMPAT  Four columns to CSV, on any MATLAB or Octave.
fid = fopen(fname,'w');
fprintf(fid,'ell,band,theta_lo,theta_hi\n');
fprintf(fid,'%d,%d,%.10g,%.10g\n', M.');
fclose(fid);
end
