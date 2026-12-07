function fig2cd_drift3d
%FIG2CD_DRIFT3D  Fig. 2(c),(d) in three dimensions: (time, r cos th, r sin th).
%
%   The companion to FIG2_DRIFT3D.  There the drift was held fixed and the
%   phase changed; here the phase is held fixed and the *rate* changed.  Two
%   runs leave the same point of Gamma_b, so they coincide exactly until the
%   drift and separate inside it: the fast one is overtaken by the climbing
%   boundary and lost, the slow one keeps ahead and is carried to Gamma_a.
%
%     (c) two-attractor model   rdot = -kap r (r-h)(r-rho)
%     (d) three-cycle model     rdot = -kap r (r-b)(r-m)(r-rho)
%
%   with rho(th) = R + a cos(th - th_c) and thdot = omega.  The input is
%   carried from (R_b,h_b) = (1.00,0.65) to (R_a,h_a) = (1.30,0.92) by a
%   smooth S-shaped drift centred on t = 3T,
%
%       s(t) = 0.5*(1 + tanh((t - 3T)/tau)),
%       R(t) = R_b + s (R_a - R_b),   h(t) = h_b + s (h_a - h_b),
%
%   reported through its 10-90 per cent rise time t_d = 2.1972*tau.  The two
%   rise times shown, 0.009 T and 0.020 T, straddle the critical value
%   t_d* = 0.0138 T (model 2) and 0.0140 T (model 5).  Nothing is switched and
%   nothing bifurcates: both frozen systems are bistable at every instant of
%   either drift.
%
%   The sensitive arc belongs to the drift, not to the geometry alone, and
%   this script computes it for both rates.  At t_d = 0.009 T it is a finite
%   arc, drawn thick on Gamma_b at the t = 0 face; at t_d = 0.020 T it is
%   EMPTY -- no phase tips at all -- which is why only one arc appears.  Both
%   are printed to the console.
%
%   HOUSE STYLE (same in every figure of the paper, see FIGURE_STYLE.md)
%     blue   #1f77b4  before-change objects (Gamma_b, Sigma_b); the run that
%                     survives
%     red    #d62728  after-change objects  (Gamma_a, Sigma_a)
%     orange #d95f02  the sensitive arc; the run that tips
%     green  #1b9e77  the inner attracting cycle r = b
%     black           the collapsed state r = 0; the shared initial condition
%     grey   #8a8a8a  guides (here, the instant the drift is centred on)
%     solid = attracting cycle or trajectory;  dashed = basin boundary;
%     dotted = guide.  Filled circle = initial condition.
%
%   The surviving run is drawn wider and the tipping run laid on top of it, so
%   that before the drift the shared segment reads as one curve with a blue
%   edge, and after it the two are plainly separate.
%
%   Expected values (validated against an independent Python/Radau run):
%     t_d = 0.009 T : sensitive arc [0.5097,0.6107], D = 0.101 (model 2) and
%                     [0.5175,0.6162], D = 0.099 (model 5)
%     t_d = 0.020 T : empty in both models
%     The tipped run reaches r = 0 in (c) and settles on r = b = 0.35 in (d);
%     the surviving run rises to Gamma_a in both, with r(6T) = 1.2044.
%
%   Writes fig2cd_drift3d.fig (editable in MATLAB) and fig2cd_drift3d.pdf
%   (fully vector, so it stays editable in a vector editor).  Nothing in the
%   figure uses transparency: any FaceAlpha < 1 makes exportgraphics fall back
%   to a raster image.  No toolboxes required.
%
%   GNU Octave: its ode15s is an IDA wrapper that fails on this problem.
%   Set SOLVER = @ode45 below.

SOLVER = @ode15s;          % MATLAB: stiff solver.  Octave: use @ode45.

% ------------------------------------------------------------- house palette
BEF = [0.122 0.467 0.706];      % before / survives
AFT = [0.839 0.153 0.157];      % after
FAT = [0.851 0.373 0.008];      % sensitive arc / tips
INN = [0.106 0.620 0.467];      % inner cycle r = b
ANA = [0 0 0];                  % collapsed state; shared initial condition
GUI = [0.541 0.541 0.541];      % guides

% ---------------------------------------------------------------- parameters
P.a   = 0.10;  P.thc = 0;  P.om = 2*pi;
P.Rb  = 1.00;  P.hb  = 0.65;               % before the drift
P.Ra  = 1.30;  P.ha  = 0.92;               % after  the drift
P.tsw = 3;                                 % centre of the drift, units of T
TE    = 6;                                 % end of the window, units of T
RISE  = 2.1972246;                         % t_d = RISE * tau
tdF   = 0.009;   tauF = tdF/RISE;          % fast drift: tips
tdS   = 0.020;   tauS = tdS/RISE;          % slow drift: survives
WIN   = 10;                                % drift is over by tsw + WIN*tau

% panel, title, kappa, inner cycle (empty for model 2), the shared phase
PAN = { '(c)','two-attractor model', 60, [],   0.5620 ;
        '(d)','three-cycle model',   90, 0.35, 0.5682 };

fig = figure('Units','inches','Position',[1 1 7.2 3.3], ...
             'Color','w','PaperPositionMode','auto');

for k = 1:size(PAN,1)
    lab = PAN{k,1}; ttl = PAN{k,2}; kap = PAN{k,3};
    bInner = PAN{k,4}; th0 = PAN{k,5};
    inner = [];
    if ~isempty(bInner), inner = bInner; end

    ax = subplot(1,2,k); hold(ax,'on'); grid(ax,'on'); box(ax,'off');

    [th,Gb] = frozenCycle(kap,[inner P.hb],P.Rb,P,SOLVER);
    [~ ,Ga] = frozenCycle(kap,[inner P.ha],P.Ra,P,SOLVER);

    % ---- the sensitive arc at each rate, computed -------------------------
    %   th and Gb are passed in: the frozen cycle is settled once per panel,
    %   not once per phase, or the scan below would dominate the runtime.
    arcF = fatalArc(kap,inner,P,tauF,WIN,SOLVER,th,Gb);
    arcS = fatalArc(kap,inner,P,tauS,WIN,SOLVER,th,Gb);
    report(lab,tdF,arcF); report(lab,tdS,arcS);

    % ---- frozen objects as closed loops on the two end faces -------------
    ring(ax,0 ,th,Gb         ,BEF,'-' ,1.5);
    ring(ax,0 ,th,P.hb+0*th  ,BEF,'--',1.1);
    ring(ax,TE,th,Ga         ,AFT,'-' ,1.5);
    ring(ax,TE,th,P.ha+0*th  ,AFT,'--',1.1);

    if arcF(2) > arcF(1)                        % the fast drift's arc
        m = th >= arcF(1)*2*pi & th <= arcF(2)*2*pi;
        plot3(ax,0*th(m),Gb(m).*cos(th(m)),Gb(m).*sin(th(m)), ...
              '-','Color',FAT,'LineWidth',3.2,'HandleVisibility','off');
    end

    hInn = [];
    if isempty(inner)
        plot3(ax,[0 TE],[0 0],[0 0],':','Color',ANA,'LineWidth',0.9, ...
              'HandleVisibility','off');
    else
        hInn = plot3(ax,0*th,bInner*cos(th),bInner*sin(th), ...
                     '-','Color',INN,'LineWidth',1.2);
        ring(ax,TE,th,bInner+0*th,INN,'-',1.2);
    end

    % ---- the instant the drift is centred on ------------------------------
    %   An outline, not a translucent surface: any FaceAlpha < 1 makes
    %   exportgraphics rasterize the whole figure.
    sq = [-1.5 -1.5; 1.5 -1.5; 1.5 1.5; -1.5 1.5; -1.5 -1.5];
    plot3(ax,P.tsw*ones(5,1),sq(:,1),sq(:,2),':', ...
          'Color',GUI,'LineWidth',0.8,'HandleVisibility','off');

    % ---- the two runs, same phase, different rates ------------------------
    %   Slow first and wider, fast on top: before the drift they coincide, so
    %   the shared segment reads as one curve with a blue edge.
    [t,r,q] = driftRun(th0*2*pi,tauS,kap,inner,P,TE,SOLVER,th,Gb);
    hSur = plot3(ax,t,r.*cos(q),r.*sin(q),'-','Color',BEF,'LineWidth',1.7);
    [t,r,q] = driftRun(th0*2*pi,tauF,kap,inner,P,TE,SOLVER,th,Gb);
    hTip = plot3(ax,t,r.*cos(q),r.*sin(q),'-','Color',FAT,'LineWidth',0.95);
    plot3(ax,t(1),r(1)*cos(q(1)),r(1)*sin(q(1)),'o','Color',ANA, ...
          'MarkerFaceColor',ANA,'MarkerSize',3.2,'HandleVisibility','off');

    % ---- axes ------------------------------------------------------------
    xlim(ax,[0 TE]); ylim(ax,[-1.5 1.5]); zlim(ax,[-1.5 1.5]);
    set(ax,'XTick',0:2:TE,'XTickLabel',{'0','2T','4T','6T'}, ...
           'YTick',[-1 0 1],'ZTick',[-1 0 1],'FontSize',7);
    xlabel(ax,'time');
    ylabel(ax,'$r\cos\theta$','Interpreter','latex');
    zlabel(ax,'$r\sin\theta$','Interpreter','latex');
    view(ax,-62,15); pbaspect(ax,[2.1 1 1]);
    title(ax,[lab ' ' ttl],'FontWeight','normal','FontSize',8.5, ...
          'HorizontalAlignment','left','Units','normalized','Position',[0 1.02 0]);

    % ---- in-plot key -----------------------------------------------------
    text(ax,0 ,0.15,max(Gb)+0.25,'$\Gamma_{\rm b}$','Interpreter','latex', ...
         'Color',BEF,'FontSize',8);
    text(ax,TE,0.15,max(Ga)+0.26,'$\Gamma_{\rm a}$','Interpreter','latex', ...
         'Color',AFT,'FontSize',8);
    text(ax,0 ,-1.05,-1.22,'$\Sigma_{\rm b}$','Interpreter','latex', ...
         'Color',BEF,'FontSize',8);
    text(ax,TE,-1.30,-1.34,'$\Sigma_{\rm a}$','Interpreter','latex', ...
         'Color',AFT,'FontSize',8);
    text(ax,P.tsw,0.72,1.46,'drift','FontSize',7,'Color',GUI);

    lS = sprintf('$t_{\\rm d}=%.3f\\,T$  survives',tdS);
    lF = sprintf('$t_{\\rm d}=%.3f\\,T$  tips',tdF);
    if isempty(hInn)
        hL = {hSur, hTip};        lL = {lS, lF};
    else
        hL = {hSur, hTip, hInn};  lL = {lS, lF, '$r=b$'};
    end
    lg = legend(ax,[hL{:}],lL,'Interpreter','latex','FontSize',7.2, ...
                'Location','north');
    set(lg,'Box','off');
    try, lg.ItemTokenSize = [12 6]; catch, end %#ok<CTCH>
end

% ---- editable MATLAB figure, plus a fully vector PDF --------------------
if exist('savefig','file'), savefig(fig,'fig2cd_drift3d.fig');
else,                       hgsave(fig,'fig2cd_drift3d.fig'); end
if exist('exportgraphics','file')
    exportgraphics(fig,'fig2cd_drift3d.pdf','ContentType','vector');
else
    set(fig,'PaperUnits','inches','PaperSize',[7.2 3.3], ...
            'PaperPosition',[0 0 7.2 3.3]);
    print(fig,'-dpdf','-painters','fig2cd_drift3d.pdf');
end
fprintf('wrote fig2cd_drift3d.fig and fig2cd_drift3d.pdf\n');
end

% ========================================================= local functions
function report(lab,td,arc)
%REPORT  State the sensitive set found at this rate.
if arc(2) > arc(1)
    fprintf('%s t_d = %.3f T : sensitive arc = [%.4f, %.4f],  D = %.4f\n', ...
            lab, td, arc(1), arc(2), arc(2)-arc(1));
else
    fprintf('%s t_d = %.3f T : sensitive set empty, no phase tips\n', lab, td);
end
end

function ring(ax,tt,th,rr,col,ls,lw)
%RING  A closed loop drawn in the plane at a fixed time.
plot3(ax,tt+0*th,rr.*cos(th),rr.*sin(th),'Color',col,'LineStyle',ls, ...
      'LineWidth',lw,'HandleVisibility','off');
end

function s = sfrac(t,tau,P)
%SFRAC  The smooth drift profile: 0 well before t = tsw, 1 well after.
s = 0.5*(1 + tanh((t - P.tsw)/tau));
end

function v = rfield(r,th,kap,fixed,R,P)
%RFIELD  rdot = -kap r prod(r - fixed) (r - rho(th)).
rho = R + P.a*cos(th - P.thc);
p   = kap*r;
for c = fixed, p = p.*(r - c); end
v = -p.*(r - rho);
end

function v = driftField(t,r,th0,tau,kap,inner,P)
%DRIFTFIELD  The field with both radii carried by the drift of width tau.
s = sfrac(t,tau,P);
v = rfield(r,th0+P.om*t,kap,[inner P.hb+s*(P.ha-P.hb)], ...
           P.Rb+s*(P.Ra-P.Rb),P);
end

function [th,G] = frozenCycle(kap,fixed,R,P,SOLVER)
%FROZENCYCLE  The attracting cycle of the frozen system, as a graph over th.
%   Using th as the independent variable: dr/dth = rfield/omega.
f    = @(t,y) rfield(y,t,kap,fixed,R,P)/P.om;
opts = odeset('RelTol',1e-11,'AbsTol',1e-13);
[~,y1] = SOLVER(f,[0 8*2*pi],R,opts);          % settle onto the cycle
th     = linspace(0,2*pi,901).';
[~,G]  = SOLVER(f,th,y1(end),opts);            % one clean revolution
G = G(:);
end

function [t,r,q] = driftRun(th0,tau,kap,inner,P,TE,SOLVER,thg,G)
%DRIFTRUN  Start on Gamma_b at t = 0; the input then drifts through t = tsw.
r0 = interp1(thg,G,mod(th0,2*pi));
%   MaxStep keeps the solver from stepping over the drift window, which is
%   only a hundredth of a revolution wide.
opts = odeset('RelTol',1e-10,'AbsTol',1e-12,'MaxStep',0.3*tau);
t    = linspace(0,TE,9000).';
[~,r] = SOLVER(@(tt,y) driftField(tt,y,th0,tau,kap,inner,P),t,r0,opts);
r = r(:);  q = th0 + P.om*t;
end

function g = endMargin(th0,tau,kap,inner,P,WIN,SOLVER,thg,G)
%ENDMARGIN  r - h_a at the moment the drift has finished.
%   Integrated over the drift window only, which is all the criterion needs:
%   once s = 1 the boundary is the invariant circle h_a again, and a scalar
%   equation in the phase cannot cross it.
t0 = P.tsw - WIN*tau;  t1 = P.tsw + WIN*tau;
r0 = interp1(thg,G,mod(th0+P.om*t0,2*pi));
opts = odeset('RelTol',1e-10,'AbsTol',1e-12,'MaxStep',0.3*tau);
[~,r] = SOLVER(@(tt,y) driftField(tt,y,th0,tau,kap,inner,P),[t0 t1],r0,opts);
g = r(end) - P.ha;
end

function arc = fatalArc(kap,inner,P,tau,WIN,SOLVER,thg,G)
%FATALARC  The two phases at which the drifted cycle crosses h_a.
%   Returns [theta_1 theta_2]/2pi, or [0 0] when no phase tips.  A coarse
%   scan brackets the sign changes; each is then bisected.
N  = 72;
ph = linspace(0,2*pi,N+1); ph(end) = [];
v  = zeros(1,N);
for j = 1:N
    v(j) = endMargin(ph(j),tau,kap,inner,P,WIN,SOLVER,thg,G);
end
if all(v > 0)
    arc = [0 0];  return                      % no phase tips
end
roots = [];
for j = 1:N
    jj = mod(j,N) + 1;
    if v(j)*v(jj) < 0
        lo = ph(j);  hi = ph(j) + 2*pi/N;  flo = v(j);
        for it = 1:20                          % plain bisection
            mid = 0.5*(lo+hi);
            fm  = endMargin(mid,tau,kap,inner,P,WIN,SOLVER,thg,G);
            if flo*fm <= 0, hi = mid; else, lo = mid; flo = fm; end
        end
        roots(end+1) = 0.5*(lo+hi); %#ok<AGROW>
    end
end
arc = sort(roots(:).')/(2*pi);
if numel(arc) ~= 2, arc = [min(arc) max(arc)]; end
end
