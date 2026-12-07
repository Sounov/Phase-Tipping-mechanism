function fig_two_kappa(quick)
%FIG_TWO_KAPPA  One drift width, two stiffnesses: one phase tips, one does not.
%
%   fig_two_kappa        full resolution, ~20 s
%   fig_two_kappa(true)  coarse preview,  ~5 s
%
%   Reads Fig.~\ref{fig:kappatau} (the (kappa,tau) plane) along a horizontal
%   line.  At a fixed drift width tau the tipping region is an interval in the
%   stiffness, bounded on the left by the wall kappa* = 28.58 of
%   Sec.~\ref{sec:rates} and on the right by the decaying branch of
%   tau*(kappa).  This figure takes two points on one such line, at
%   tau = 0.0041 T -- the drift of Fig. 2(c), the open circle of the plane --
%   and integrates the same phase under the same drift at both:
%
%       kappa =  60 : inside the region, the phase tips
%       kappa = 170 : past the right-hand boundary, it does not
%
%   The crossing is at kappa = 136.9 for this tau.
%
%   The point of the comparison is that it runs against the narrow-drift
%   intuition of Sec.~\ref{sec:rates}.  A stiffer amplitude tracks its
%   nullcline more closely, so the kappa = 170 cycle sits DEEPER than the
%   kappa = 60 one -- troughs 0.9012 against 0.9072, both well below
%   Sigma_a = 0.92 -- and is nevertheless the one that escapes.  What saves it
%   is the same stiffness read as a rate: its amplitude relaxes fast enough to
%   climb with the boundary, where the slacker cycle is overtaken.  This is the
%   two-way pull of Sec.~\ref{sec:duration} in a single pair of runs.
%
%   Model (2) with the drift (14) of the manuscript:
%
%       rdot = -kappa r (r - h(t))(r - rho(theta,t)),   theta = theta_0 + omega t,
%       rho  = R(t) + a cos[ell (theta - theta_c)],
%       R(t) = R_b + s(t)(R_a - R_b),  h(t) = h_b + s(t)(h_a - h_b),
%       s(t) = (1/2)[1 + tanh((t - t_0)/tau)],   t_0 = 3T.
%
%   Both runs start ON Gamma_b at theta_0 and ride it for three revolutions
%   before the drift arrives, as in Fig. 2.
%
%   Writes fig_two_kappa.pdf.  No toolboxes required.
%
%   Expected output (validated against an independent Python/LSODA run at
%   rtol 1e-11):
%       kappa =  60 :  r(0) = 0.9072,  trough 0.9072,  r(6T) = 0
%       kappa = 170 :  r(0) = 0.9034,  trough 0.9012,  r(6T) = 1.2040
%       the climbing boundary overtakes the lost run at t = 3.0081 T,
%       r = 0.9151
%
%   GNU Octave: its ode15s is an IDA wrapper that fails on this problem.
%   Set SOLVER = @ode45 below; results agree to five digits.

if nargin < 1, quick = false; end

SOLVER = @ode15s;      % MATLAB: stiff solver.  Octave: use @ode45.

% ---------------------------------------------------------------- parameters
P.Rb  = 1.00;  P.hb = 0.65;        % before
P.Ra  = 1.30;  P.ha = 0.92;        % after
P.a   = 0.10;  P.ell = 1;  P.thc = 0;
P.om  = 2*pi;                      % so T = 1
P.t0  = 3.0;                       % centre of the drift
P.tau = 0.009/2.197;               % t_d = 0.009 T, the drift of Fig. 2(c)
P.slv = SOLVER;

TH0  = 0.559*2*pi;                 % centre of the fatal arc at kappa = 60
KT   = 60;                         % tips
KS   = 170;                        % survives
TEND = 6;
N    = 6001; if quick, N = 1501; end

% ------------------------------------------------------------------ the runs
[tT, rT] = drift(KT, TH0, P, TEND, N);
[tS, rS] = drift(KS, TH0, P, TEND, N);

pre = @(t,r) min(r(t < P.t0));
fprintf('tau = %.5f T,  theta0/2pi = %.3f\n', P.tau, TH0/(2*pi));
fprintf('  kappa = %3d :  r(0) = %.4f,  trough %.4f,  r(%dT) = %.4f\n', ...
        KT, rT(1), pre(tT,rT), TEND, rT(end));
fprintf('  kappa = %3d :  r(0) = %.4f,  trough %.4f,  r(%dT) = %.4f\n', ...
        KS, rS(1), pre(tS,rS), TEND, rS(end));

% the instant the climbing boundary overtakes the run that is lost
hT = P.hb + sprof(tT,P)*(P.ha - P.hb);
d  = rT - hT;
j  = find(d(1:end-1) > 0 & d(2:end) <= 0, 1, 'first');
fprintf('  overtaken at t/T = %.4f, r = %.4f\n', tT(j), rT(j));

% ==============================================================  plotting
% ------------------------------------------------------------- house style
%   Blue is the run that survives, orange the run that tips, black the moving
%   boundary Sigma(t) in a time series, grey a guide, and an open circle with
%   a white face a crossing of the state with the boundary.  See
%   FIGURE_STYLE.md.
BLUE = [0.1216 0.4667 0.7059];
ORNG = [0.8510 0.3725 0.0078];
GREY = [0.5412 0.5412 0.5412];

tg = linspace(0, TEND, 4001);
hg = P.hb + sprof(tg,P)*(P.ha - P.hb);

fig = figure('Units','inches','Position',[1 1 3.37 3.45], ...
             'Color','w','PaperPositionMode','auto');
box_ = {[0.155 0.575 0.815 0.375], [0.155 0.115 0.815 0.375]};
lims = {[0 TEND -0.03 1.45], ...
        [P.t0-0.035 P.t0+0.035 0.880 0.948]};
tag  = {'(a)','(b)'};

for k = 1:2
    ax = axes('Parent',fig,'Units','normalized','Position',box_{k}); %#ok<LAXES>
    hold(ax,'on'); box(ax,'on');

    hSig = plot(ax, tg, hg, '--', 'Color','k', 'LineWidth',0.9);
    hTip = plot(ax, tT, rT, '-', 'Color',ORNG, 'LineWidth',1.3);
    hSur = plot(ax, tS, rS, '-', 'Color',BLUE, 'LineWidth',1.3);
    plot(ax, [P.t0 P.t0], lims{k}(3:4), ':', 'Color',GREY, 'LineWidth',0.7);
    plot(ax, tT(j), rT(j), 'o', 'MarkerFaceColor','w', 'MarkerEdgeColor','k', ...
         'LineWidth',0.8, 'MarkerSize',3.6);

    axis(ax, lims{k});
    set(ax,'FontSize',6.8,'LineWidth',0.6,'TickDir','out','Layer','top');
    ylabel(ax,'$r$','Interpreter','latex','FontSize',7.6);
    text(ax, 0.018, 0.955, tag{k}, 'Units','normalized', ...
         'FontSize',7.6, 'VerticalAlignment','top');

    if k == 1
        set(ax,'XTickLabel',[]);
        keep = get(ax,'Position');
        lg = legend(ax, [hSig hTip hSur], ...
                    {'$\Sigma(t)$','$\kappa=60$, tips','$\kappa=170$, survives'}, ...
                    'Interpreter','latex','FontSize',6.4);
        set(lg,'Box','off','Units','normalized', ...
               'Position',[0.205 0.615 0.34 0.105]);
        set(ax,'Position',keep);
        try, lg.ItemTokenSize = [14 6]; catch, end %#ok<CTCH>
    else
        xlabel(ax,'$t/T$','Interpreter','latex','FontSize',7.6);
        plot(ax, lims{k}(1:2), [P.ha P.ha], ':', 'Color',GREY, 'LineWidth',0.7);
        text(ax, P.t0-0.033, P.ha+0.0012, '$\Sigma_{\mathrm{a}}$', ...
             'Interpreter','latex','FontSize',6.6,'Color',GREY, ...
             'VerticalAlignment','bottom');
    end
end

% ----------------------------------------------------------------- export
if exist('exportgraphics','file')
    exportgraphics(fig,'fig_two_kappa.pdf','ContentType','vector');
else
    set(fig,'PaperUnits','inches','PaperSize',[3.37 3.45], ...
            'PaperPosition',[0 0 3.37 3.45]);
    print(fig,'-dpdf','-painters','fig_two_kappa.pdf');
end
fprintf('wrote fig_two_kappa.pdf\n');
end

% =========================================================== local functions
function s = sprof(t, P)
%SPROF  The drift profile of Eq. (14), 0 -> 1 through tanh.
s = 0.5*(1 + tanh((t - P.t0)/P.tau));
end

function [t, r] = drift(kap, th0, P, tend, N)
%DRIFT  One run: the state starts on Gamma_b at th0 and meets the drift at t_0.
r0 = gammaB(kap, th0, P);
f  = @(tt, y) -kap * y * (y - (P.hb + sprof(tt,P)*(P.ha-P.hb))) * ...
              (y - (P.Rb + sprof(tt,P)*(P.Ra-P.Rb) ...
                    + P.a*cos(P.ell*(th0 + P.om*tt - P.thc))));
% the decision happens inside a window of width tau, so the solver is held to
% a step small against it and the output grid is refined there
opts = odeset('RelTol',1e-10,'AbsTol',1e-12,'MaxStep',P.tau/6);
t    = unique([linspace(0, tend, N), ...
               linspace(P.t0-0.06, P.t0+0.06, max(round(N/2),801))]);
[~, y] = P.slv(f, t, r0, opts);
r = y(:).';
end

function r = gammaB(kap, th0, P)
%GAMMAB  The frozen cycle Gamma_b at one phase, continued on the cylinder.
f = @(th, y) -(kap/P.om) * y * (y - P.hb) * ...
             (y - (P.Rb + P.a*cos(P.ell*(th - P.thc))));
opts = odeset('RelTol',1e-11,'AbsTol',1e-13);
[~, y] = P.slv(f, [th0, th0 + 10*pi], P.Rb, opts);
r = y(end);
end
