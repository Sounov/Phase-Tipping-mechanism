function fig_filter(quick)
%FIG_FILTER  The attracting cycle as a filtered copy of its nullcline
%            (Fig. 3 of the P-tipping manuscript, Sec. III B).
%
%   fig_filter        full resolution: 4001 points per curve, ~10 s
%   fig_filter(true)  coarse preview:  1001 points per curve, ~3 s
%
%   Reproduces the three-panel figure: the nullcline rho(theta), the
%   numerically continued attracting cycle Gamma(theta), and the
%   leading-order closed form (Eq. 16), at three values of the group
%   ell*n = ell*omega/mu_Gamma spanning the two limits of the filter.
%
%   Model (Eq. 2 of the manuscript), reduced to the cylinder by dividing by
%   thetadot = omega:
%
%       dr/dtheta = -(kappa/omega) r (r - h)(r - rho(theta)),
%       rho(theta) = R + a cos[ell (theta - theta_c)],   theta_c = 0.
%
%   Linearising about rho gives the first-order low-pass response
%
%       Gamma(theta) = R + a A_G cos[ell(theta - theta_c) - phi_G] + O(a^2),
%       A_G = 1/sqrt(1 + (ell n)^2),   phi_G = atan(ell n),   n = omega/mu_G,
%
%   with mu_G = kappa R (R - h) the amplitude relaxation rate (Eq. 9).  Only
%   kappa/omega enters, so the three panels are reached either by varying
%   omega at fixed kappa (done here) or kappa at fixed omega.
%
%   Writes fig_filter.pdf.  No toolboxes required.
%
%   Expected output (validated against an independent Python/LSODA run at
%   rtol 1e-11, and against the published caption):
%       ell n = 0.100 :  A_G = 0.99504,  trough 0.90112  (closed form 0.90050)
%       ell n = 0.299 :  A_G = 0.95801,  trough 0.90716  (closed form 0.90420)
%       ell n = 1.000 :  A_G = 0.70711,  trough 0.93331  (closed form 0.92929)
%   The continued cycle sits above the closed form by the O(a^2) correction,
%   which is a pure second harmonic and lifts the trough.
%
%   GNU Octave: its ode15s is an IDA wrapper that fails on this problem.
%   Set SOLVER = @ode45 below; results agree to five digits.

if nargin < 1, quick = false; end

SOLVER = @ode15s;      % MATLAB: stiff solver.  Octave: use @ode45.

% ---------------------------------------------------------------- parameters
P.kap = 60;        % stiffness of the radial field
P.R   = 1.00;      % mean radius of the nullcline
P.a   = 0.10;      % modulation amplitude
P.h   = 0.65;      % basin boundary (repelling circle)
P.ell = 1;         % number of lobes of the nullcline
P.thc = 0;         % phase of the deepest point of rho
P.slv = SOLVER;

muG = P.kap*P.R*(P.R - P.h);          % Eq. (9):  mu_Gamma = kappa R (R - h)
lns = [0.100 0.299 1.000];            % the group ell*n, one per panel
tag = {'(a)','(b)','(c)'};

N = 4001; if quick, N = 1001; end

% ------------------------------------------------- continue the three cycles
Q = struct('ln',{},'om',{},'th',{},'r',{},'AG',{},'phi',{}, ...
           'xmin',{},'rmin',{},'xcf',{},'rcf',{});
for k = 1:numel(lns)
    ln  = lns(k);
    om  = ln*muG/P.ell;               % n = omega/mu_G, so ell n fixes omega
    [th, r] = cycleG(om, P, N);

    AG  = 1/sqrt(1 + ln^2);           % Eq. (18): gain
    phi = atan(ln);                   % Eq. (18): lag

    [rmin, i] = min(r);               % trough of the continued cycle
    xcf  = (P.thc + (pi + phi)/P.ell)/(2*pi);   % trough of the closed form
    rcf  = P.R - P.a*AG;

    Q(k).ln = ln;  Q(k).om = om;  Q(k).th = th;  Q(k).r = r;
    Q(k).AG = AG;  Q(k).phi = phi;
    Q(k).xmin = th(i)/(2*pi);  Q(k).rmin = rmin;
    Q(k).xcf  = xcf;           Q(k).rcf  = rcf;

    fprintf(['ell n = %.3f :  omega = %7.4f,  A_G = %.5f,  phi_G = %.5f,  ' ...
             'trough %.5f at theta/2pi = %.4f  (closed form %.5f at %.4f)\n'], ...
            ln, om, AG, phi, rmin, Q(k).xmin, rcf, xcf);
end

% ==============================================================  plotting
% ------------------------------------------------------------- house style
%   Blue is the before-change attractor Gamma_b, black is the closed form,
%   grey is a guide; the nullcline is not an invariant curve of the flow, so
%   it is drawn as a grey dashed guide rather than given a colour of its own.
%   See FIGURE_STYLE.md.
BLUE = [0.1216 0.4667 0.7059];   % Gamma, the attracting cycle
GREY = [0.5412 0.5412 0.5412];   % guides: rho, the level R - a
BLACK = [0 0 0];                 % closed form

XLIM = [0 1];
YLIM = [0.868 1.126];
YBAR = 0.8875;                   % height of the lag bar
CAP  = 0.0085;                   % half-height of its end caps

fig = figure('Units','inches','Position',[1 1 3.33 3.71], ...
             'Color','w','PaperPositionMode','auto');

% panel boxes, top to bottom: tight, with room for the shared x axis below
pos = [0.150 0.690 0.820 0.228;
       0.150 0.420 0.820 0.228;
       0.150 0.150 0.820 0.228];

for k = 1:3
    ax = axes('Parent',fig,'Units','normalized','Position',pos(k,:)); %#ok<LAXES>
    hold(ax,'on'); box(ax,'off');
    xlim(ax,XLIM); ylim(ax,YLIM);
    set(ax,'XTick',0:0.25:1,'YTick',[0.9 1.1], ...
           'FontSize',6.8,'LineWidth',0.6,'TickDir','out','Layer','top');

    x   = Q(k).th/(2*pi);
    rho = P.R + P.a*cos(P.ell*(Q(k).th - P.thc));
    gcf_ = P.R + P.a*Q(k).AG*cos(P.ell*(Q(k).th - P.thc) - Q(k).phi);

    % the depth the nullcline reaches: the gap to the trough is the attenuation
    plot(ax, XLIM, [P.R-P.a P.R-P.a], ':', 'Color',GREY, ...
         'LineWidth',0.7, 'HandleVisibility','off');

    h1 = plot(ax, x, rho,  '--', 'Color',GREY,  'LineWidth',0.9);
    h2 = plot(ax, x, gcf_, ':',  'Color',BLACK, 'LineWidth',1.1);
    h3 = plot(ax, x, Q(k).r, '-','Color',BLUE,  'LineWidth',1.4);

    % ---- the lag, read between the two troughs
    x1 = (P.thc + pi/P.ell)/(2*pi);          % trough of rho
    x2 = Q(k).xmin;                          % trough of Gamma
    plot(ax, [x1 x2], [YBAR YBAR], '-', 'Color',BLACK, ...
         'LineWidth',0.6, 'HandleVisibility','off');
    plot(ax, [x1 x1], YBAR+[-CAP CAP], '-', 'Color',BLACK, ...
         'LineWidth',0.6, 'HandleVisibility','off');
    plot(ax, [x2 x2], YBAR+[-CAP CAP], '-', 'Color',BLACK, ...
         'LineWidth',0.6, 'HandleVisibility','off');
    text(ax, (x1+x2)/2, YBAR+0.008, '$\varphi_\Gamma$', ...
         'Interpreter','latex','FontSize',6.6,'Color',BLACK, ...
         'HorizontalAlignment','center','VerticalAlignment','bottom');

    % ---- panel label, inside the box
    text(ax, 0.018, 1.118, sprintf('%s $\\ell n=%.3f$, $A_\\Gamma=%.3f$', ...
         tag{k}, Q(k).ln, Q(k).AG), ...
         'Interpreter','latex','FontSize',7.0, ...
         'HorizontalAlignment','left','VerticalAlignment','top');

    ylabel(ax,'$r$','Interpreter','latex','FontSize',7.6);

    if k == 3
        xlabel(ax,'$\theta/2\pi$','Interpreter','latex','FontSize',7.6);
        text(ax, 0.012, P.R-P.a+0.006, '$R-a$', ...
             'Interpreter','latex','FontSize',6.6,'Color',GREY, ...
             'VerticalAlignment','bottom');
    else
        set(ax,'XTickLabel',[]);
    end

    if k == 1
        % a legend placed by Location would resize the axes under it, so it is
        % positioned by hand and the panel box restored afterwards
        keep = get(ax,'Position');
        lg = legend(ax,[h1 h2 h3], ...
                    {'$\rho(\theta)$','closed form','$\Gamma(\theta)$'}, ...
                    'Interpreter','latex','FontSize',6.6, ...
                    'Orientation','horizontal');
        set(lg,'Box','off','Units','normalized', ...
               'Position',[0.150 0.936 0.820 0.050]);
        set(ax,'Position',keep);
        try, lg.ItemTokenSize = [12 6]; catch, end %#ok<CTCH>
    end
end

% ----------------------------------------------------------------- export
if exist('exportgraphics','file')
    exportgraphics(fig,'fig_filter.pdf','ContentType','vector');
else
    set(fig,'PaperUnits','inches','PaperSize',[3.33 3.71], ...
            'PaperPosition',[0 0 3.33 3.71]);
    print(fig,'-dpdf','-painters','fig_filter.pdf');
end
fprintf('wrote fig_filter.pdf\n');
end

% =========================================================== local functions
function [th, r] = cycleG(om, P, N)
%CYCLEG  One period of the attracting cycle Gamma, after a burn-in.
%   The amplitude contracts by exp(-2*pi/n) per revolution, so five
%   revolutions put the transient far below the plotting resolution even at
%   the slackest panel (ell n = 1, where the factor is 3e-14).
nper = 6;
f    = @(t, y) -(P.kap/om) * y * (y - P.h) * ...
               (y - (P.R + P.a*cos(P.ell*(t - P.thc))));
opts = odeset('RelTol',1e-10,'AbsTol',1e-12);
[~, y1] = P.slv(f, [0, (nper-1)*2*pi], P.R, opts);        % burn-in
th      = linspace(0, 2*pi, N);
[~, y2] = P.slv(f, th + (nper-1)*2*pi, y1(end), opts);    % one clean period
r = y2(:).';
end
