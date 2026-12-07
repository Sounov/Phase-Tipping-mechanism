function fig2_drift3d
%FIG2_DRIFT3D  Fig. 2(a),(b) in three dimensions: (time, r cos th, r sin th).
%
%   The same two events as panels (a) and (b) of Fig. 2 -- one smooth drift,
%   one sensitive phase and one safe phase -- drawn on the cylinder in the
%   style of Alkhayuon, Tyson & Wieczorek.  The frozen invariant objects are
%   closed loops on the two end faces of the box and the trajectory spirals
%   along the time axis between them.
%
%     (a) two-attractor model   rdot = -kap r (r-h)(r-rho)
%     (b) three-cycle model     rdot = -kap r (r-b)(r-m)(r-rho)
%
%   with rho(th) = R + a cos(th - th_c) and thdot = omega.  The input is
%   carried from (R_b,h_b) = (1.00,0.65) to (R_a,h_a) = (1.30,0.92) by a
%   smooth S-shaped drift centred on t = 3T,
%
%       s(t) = 0.5*(1 + tanh((t - 3T)/tau)),
%       R(t) = R_b + s (R_a - R_b),   h(t) = h_b + s (h_a - h_b),
%
%   reported through its 10-90 per cent rise time t_d = 2.1972*tau, which is
%   what the paper quotes.  Nothing is switched: the drift is continuous, and
%   both frozen systems are bistable at every instant of it.
%
%   The sensitive arc of Gamma_b is computed here, not assumed: a phase is
%   sensitive when the run launched from it is below h_a at the moment the
%   drift has finished.  The two endpoints are then bracketed and bisected.
%
%   HOUSE STYLE (same in every figure of the paper, see FIGURE_STYLE.md)
%     blue   #1f77b4  before-change objects (Gamma_b, Sigma_b); the run that
%                     survives
%     red    #d62728  after-change objects  (Gamma_a, Sigma_a)
%     orange #d95f02  the sensitive arc; the run that tips
%     green  #1b9e77  the inner attracting cycle r = b
%     black           the collapsed state r = 0
%     grey   #8a8a8a  guides (here, the instant the drift is centred on)
%     solid = attracting cycle or trajectory;  dashed = basin boundary;
%     dotted = guide.  Filled circle = initial condition.
%
%   Expected values (validated against an independent Python/Radau run):
%     at t_d = 0.009 T the sensitive arc is [0.5097,0.6107] in theta/2pi with
%     D = 0.101, deepest phase 0.5620 (model 2), and [0.5175,0.6162] with
%     D = 0.099, deepest phase 0.5682 (model 5).  The critical rise time is
%     t_d* = 0.0138 T and 0.0140 T, i.e. mu_Gamma t_d* = 0.290 and 0.286, so
%     the drift shown is well inside the tipping regime.  The tipped run
%     reaches r = 0 in (a) and settles on r = b = 0.35 in (b); the safe run
%     rises to Gamma_a in both, with r(6T) = 1.2044.
%
%   Writes fig2_drift3d.fig (editable in MATLAB) and fig2_drift3d.pdf (fully
%   vector, so it stays editable in a vector editor).  Nothing in the figure
%   uses transparency: any FaceAlpha < 1 makes exportgraphics fall back to a
%   raster image.  No toolboxes required.
%
%   GNU Octave: its ode15s is an IDA wrapper that fails on this problem.
%   Set SOLVER = @ode45 below.

SOLVER = @ode15s;          % MATLAB: stiff solver.  Octave: use @ode45.

% ------------------------------------------------------------- house palette
BEF = [0.122 0.467 0.706];      % before / survives
AFT = [0.839 0.153 0.157];      % after
FAT = [0.851 0.373 0.008];      % sensitive arc / tips
INN = [0.106 0.620 0.467];      % inner cycle r = b
ANA = [0 0 0];                  % the collapsed state
GUI = [0.541 0.541 0.541];      % guides

% ---------------------------------------------------------------- parameters
P.a   = 0.10;  P.thc = 0;  P.om = 2*pi;
P.Rb  = 1.00;  P.hb  = 0.65;               % before the drift
P.Ra  = 1.30;  P.ha  = 0.92;               % after  the drift
P.tsw = 3;                                 % centre of the drift, units of T
TE    = 6;                                 % end of the window, units of T
RISE  = 2.1972246;                         % t_d = RISE * tau
td    = 0.009;                             % rise time shown
tau   = td/RISE;
P.tau = tau;
WIN   = 10;                                % drift is over by tsw + WIN*tau

% panel, title, kappa, inner cycle (empty for model 2), sensitive phase, safe
PAN = { '(a)','two-attractor model', 60, [],   0.5620, 0.05 ;
        '(b)','three-cycle model',   90, 0.35, 0.5682, 0.05 };

fig = figure('Units','inches','Position',[1 1 7.2 3.3], ...
             'Color','w','PaperPositionMode','auto');

for k = 1:size(PAN,1)
    lab = PAN{k,1}; ttl = PAN{k,2}; kap = PAN{k,3};
    bInner = PAN{k,4}; thF = PAN{k,5}; thS = PAN{k,6};
    inner = [];
    if ~isempty(bInner), inner = bInner; end

    ax = subplot(1,2,k); hold(ax,'on'); grid(ax,'on'); box(ax,'off');

    [th,Gb] = frozenCycle(kap,[inner P.hb],P.Rb,P,SOLVER);
    [~ ,Ga] = frozenCycle(kap,[inner P.ha],P.Ra,P,SOLVER);

    % ---- the sensitive arc of Gamma_b, computed ---------------------------
    %   th and Gb are passed in: the frozen cycle is settled once per panel,
    %   not once per phase, or the scan below would dominate the runtime.
    arc = fatalArc(kap,inner,P,WIN,SOLVER,th,Gb);
    fprintf('%s sensitive arc = [%.4f, %.4f],  D = %.4f\n', ...
            lab, arc(1), arc(2), arc(2)-arc(1));

    % ---- frozen objects as closed loops on the two end faces -------------
    ring(ax,0 ,th,Gb              ,BEF,'-' ,1.5);
    ring(ax,0 ,th,P.hb+0*th       ,BEF,'--',1.1);
    ring(ax,TE,th,Ga              ,AFT,'-' ,1.5);
    ring(ax,TE,th,P.ha+0*th       ,AFT,'--',1.1);

    m  = th >= arc(1)*2*pi & th <= arc(2)*2*pi;        % the sensitive arc
    plot3(ax,0*th(m),Gb(m).*cos(th(m)),Gb(m).*sin(th(m)), ...
          '-','Color',FAT,'LineWidth',3.2,'HandleVisibility','off');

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

    % ---- the two runs ----------------------------------------------------
    [t,r,q] = driftRun(thS*2*pi,kap,inner,P,TE,SOLVER,th,Gb);
    hSur = plot3(ax,t,r.*cos(q),r.*sin(q),'-','Color',BEF,'LineWidth',0.95);
    plot3(ax,t(1),r(1)*cos(q(1)),r(1)*sin(q(1)),'o','Color',BEF, ...
          'MarkerFaceColor',BEF,'MarkerSize',3.2,'HandleVisibility','off');
    [t,r,q] = driftRun(thF*2*pi,kap,inner,P,TE,SOLVER,th,Gb);
    hTip = plot3(ax,t,r.*cos(q),r.*sin(q),'-','Color',FAT,'LineWidth',0.95);
    plot3(ax,t(1),r(1)*cos(q(1)),r(1)*sin(q(1)),'o','Color',FAT, ...
          'MarkerFaceColor',FAT,'MarkerSize',3.2,'HandleVisibility','off');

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

    if isempty(hInn)
        hL = {hTip, hSur};  lL = {'tips','survives'};
    else
        hL = {hTip, hSur, hInn};  lL = {'tips','survives','$r=b$'};
    end
    lg = legend(ax,[hL{:}],lL,'Interpreter','latex','FontSize',7.2, ...
                'Orientation','horizontal','Location','north');
    set(lg,'Box','off');
    try, lg.ItemTokenSize = [12 6]; catch, end %#ok<CTCH>
end

% ---- editable MATLAB figure, plus a fully vector PDF --------------------
if exist('savefig','file'), savefig(fig,'fig2_drift3d.fig');
else,                       hgsave(fig,'fig2_drift3d.fig'); end
if exist('exportgraphics','file')
    exportgraphics(fig,'fig2_drift3d.pdf','ContentType','vector');
else
    set(fig,'PaperUnits','inches','PaperSize',[7.2 3.3], ...
            'PaperPosition',[0 0 7.2 3.3]);
    print(fig,'-dpdf','-painters','fig2_drift3d.pdf');
end
fprintf('wrote fig2_drift3d.fig and fig2_drift3d.pdf\n');
end

% ========================================================= local functions
function ring(ax,tt,th,rr,col,ls,lw)
%RING  A closed loop drawn in the plane at a fixed time.
plot3(ax,tt+0*th,rr.*cos(th),rr.*sin(th),'Color',col,'LineStyle',ls, ...
      'LineWidth',lw,'HandleVisibility','off');
end

function s = sfrac(t,P)
%SFRAC  The smooth drift profile: 0 well before t = tsw, 1 well after.
s = 0.5*(1 + tanh((t - P.tsw)/P.tau));
end

function v = rfield(r,th,kap,fixed,R,P)
%RFIELD  rdot = -kap r prod(r - fixed) (r - rho(th)).
rho = R + P.a*cos(th - P.thc);
p   = kap*r;
for c = fixed, p = p.*(r - c); end
v = -p.*(r - rho);
end

function v = driftField(t,r,th0,kap,inner,P)
%DRIFTFIELD  The field with both radii carried by the drift.
s = sfrac(t,P);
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

function [t,r,q] = driftRun(th0,kap,inner,P,TE,SOLVER,thg,G)
%DRIFTRUN  Start on Gamma_b at t = 0; the input then drifts through t = tsw.
r0 = interp1(thg,G,mod(th0,2*pi));
%   MaxStep keeps the solver from stepping over the drift window, which is
%   only a hundredth of a revolution wide.
opts = odeset('RelTol',1e-10,'AbsTol',1e-12,'MaxStep',0.3*P.tau);
t    = linspace(0,TE,9000).';
[~,r] = SOLVER(@(tt,y) driftField(tt,y,th0,kap,inner,P),t,r0,opts);
r = r(:);  q = th0 + P.om*t;
end

function g = endMargin(th0,kap,inner,P,WIN,SOLVER,thg,G)
%ENDMARGIN  r - h_a at the moment the drift has finished.
%   Integrated over the drift window only, which is all the criterion needs:
%   once s = 1 the boundary is the invariant circle h_a again, and a scalar
%   equation in the phase cannot cross it.
t0 = P.tsw - WIN*P.tau;  t1 = P.tsw + WIN*P.tau;
r0 = interp1(thg,G,mod(th0+P.om*t0,2*pi));
opts = odeset('RelTol',1e-10,'AbsTol',1e-12,'MaxStep',0.3*P.tau);
[~,r] = SOLVER(@(tt,y) driftField(tt,y,th0,kap,inner,P),[t0 t1],r0,opts);
g = r(end) - P.ha;
end

function arc = fatalArc(kap,inner,P,WIN,SOLVER,thg,G)
%FATALARC  The two phases at which the drifted cycle crosses h_a.
%   Returns [theta_1 theta_2]/2pi.  A coarse scan brackets the sign changes;
%   each is then bisected.  Takes about 110 short integrations per panel.
N  = 72;
ph = linspace(0,2*pi,N+1); ph(end) = [];
v  = zeros(1,N);
for j = 1:N
    v(j) = endMargin(ph(j),kap,inner,P,WIN,SOLVER,thg,G);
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
            fm  = endMargin(mid,kap,inner,P,WIN,SOLVER,thg,G);
            if flo*fm <= 0, hi = mid; else, lo = mid; flo = fm; end
        end
        roots(end+1) = 0.5*(lo+hi); %#ok<AGROW>
    end
end
arc = sort(roots(:).')/(2*pi);
if numel(arc) ~= 2, arc = [min(arc) max(arc)]; end
end
