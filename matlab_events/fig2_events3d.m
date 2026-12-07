function fig2_events3d
%FIG2_EVENTS3D  Tipping and rescue events in (time, r cos th, r sin th).
%
%   Three-dimensional version of Fig. 2, in the style of Alkhayuon, Tyson &
%   Wieczorek: the frozen invariant objects are drawn as closed loops on the
%   two end faces of the box, and the trajectory spirals along the time axis
%   between them.
%
%     (a) two-attractor model   rdot = -kap r (r-h)(r-rho)
%     (b) three-cycle model     rdot = -kap r (r-b)(r-m)(r-rho)
%
%   with rho(th) = R + a cos(th - th_c) and thdot = omega.  The input is
%   switched permanently at t = 3T.  Two runs are shown per panel: one
%   started at a phase inside the fatal arc, one outside it.  They are
%   indistinguishable until the switch.
%
%   Green   Gamma_b, Gamma_a  attracting cycles before / after
%   Blue    Sigma_b, Sigma_a  basin boundaries (exact circles)
%   Orange  the inner attractor: the origin in (a), the cycle r = b in (b)
%   Magenta the run that tips;  navy the run that survives
%
%   Writes fig2_events3d.fig (editable in MATLAB) and fig2_events3d.pdf
%   (fully vector, so it stays editable in a vector editor).  Nothing in
%   the figure uses transparency, because any FaceAlpha < 1 makes
%   exportgraphics fall back to a raster image.  No toolboxes required.
%
%   Expected values (validated against an independent Python/Radau run):
%     model (2):  Gamma_b has min 0.907235, max 1.097598; fatal arc
%                 [0.4702, 0.6475] in theta/2pi.  The run at 0.5589 reaches
%                 r = 0; the run at 0.05 rises to Gamma_a.
%     model (5):  fatal arc [0.4799, 0.6505]; the tipped run settles on
%                 r = b = 0.35.
%
%   GNU Octave: its ode15s is an IDA wrapper that fails on this problem.
%   Set SOLVER = @ode45 below.

SOLVER = @ode15s;          % MATLAB: stiff solver.  Octave: use @ode45.

P.a   = 0.10;   P.thc = 0;      P.om = 2*pi;
P.Rb  = 1.00;   P.hb  = 0.65;              % before the switch
P.Ra  = 1.30;   P.ha  = 0.92;              % after  the switch
P.tsw = 3;                                 % switch time, in units of T
TE    = 6;                                 % end of the window, in units of T

GRN=[0.102 0.588 0.255]; BLU=[0.173 0.498 0.722];
ORA=[0.941 0.498 0.035]; MAG=[0.839 0.165 0.859]; NAV=[0.071 0.227 0.388];

% panel, title, kappa, pre-roots, post-roots, fatal phase, safe phase, inner cycle
PAN = { '(a)','two-attractor model', 60, P.hb,        P.ha,        0.5589, 0.05, [] ;
        '(b)','three-cycle model',   90,[0.35 P.hb], [0.35 P.ha],  0.5652, 0.05, 0.35 };

fig = figure('Units','inches','Position',[1 1 7.2 3.6], ...
             'Color','w','PaperPositionMode','auto');

for k = 1:size(PAN,1)
    lab=PAN{k,1}; ttl=PAN{k,2}; kap=PAN{k,3};
    fpre=PAN{k,4}; fpost=PAN{k,5}; thF=PAN{k,6}; thS=PAN{k,7}; bInner=PAN{k,8};

    ax = subplot(1,2,k); hold(ax,'on'); grid(ax,'on'); box(ax,'off');

    [th,Gb] = frozenCycle(kap,fpre ,P.Rb,P,SOLVER);
    [~ ,Ga] = frozenCycle(kap,fpost,P.Ra,P,SOLVER);

    % ---- frozen objects as closed loops on the two end faces -------------
    ring(ax,0 ,th,Gb                 ,GRN,'-' ,1.8);
    ring(ax,TE,th,Ga                 ,GRN,'-' ,1.8);
    ring(ax,0 ,th,fpre(end)+0*th     ,BLU,'--',1.4);
    ring(ax,TE,th,fpost(end)+0*th    ,BLU,'--',1.4);
    if isempty(bInner)
        plot3(ax,[0 TE],[0 0],[0 0],'.','Color',ORA,'MarkerSize',13);
    else
        ring(ax,0 ,th,bInner+0*th,ORA,'-',1.4);
        ring(ax,TE,th,bInner+0*th,ORA,'-',1.4);
    end

    % ---- the instant of the switch ---------------------------------------
    %   Drawn as an outline, not a translucent surface: any FaceAlpha < 1
    %   makes exportgraphics rasterize the whole figure, which would leave
    %   the PDF uneditable.
    sq = [-1.5 -1.5; 1.5 -1.5; 1.5 1.5; -1.5 1.5; -1.5 -1.5];
    plot3(ax,P.tsw*ones(5,1),sq(:,1),sq(:,2),':', ...
          'Color',[.55 .55 .55],'LineWidth',0.8,'HandleVisibility','off');

    % ---- the two runs ----------------------------------------------------
    [t,r,q] = runEvent(thS*2*pi,kap,fpre,fpost,P,TE,SOLVER);
    hSur = plot3(ax,t,r.*cos(q),r.*sin(q),'Color',NAV,'LineWidth',1.05);
    [t,r,q] = runEvent(thF*2*pi,kap,fpre,fpost,P,TE,SOLVER);
    hTip = plot3(ax,t,r.*cos(q),r.*sin(q),'Color',MAG,'LineWidth',1.05);
    plot3(ax,0,r(1)*cos(q(1)),r(1)*sin(q(1)),'k.','MarkerSize',14);

    % ---- axes ------------------------------------------------------------
    xlim(ax,[0 TE]); ylim(ax,[-1.5 1.5]); zlim(ax,[-1.5 1.5]);
    set(ax,'XTick',0:2:TE,'XTickLabel',{'0','2T','4T','6T'}, ...
           'YTick',[-1 0 1],'ZTick',[-1 0 1],'FontSize',7.5);
    xlabel(ax,'time');
    ylabel(ax,'$r\cos\theta$','Interpreter','latex');
    zlabel(ax,'$r\sin\theta$','Interpreter','latex');
    view(ax,-62,15); pbaspect(ax,[2.3 1 1]);
    title(ax,[lab ' ' ttl],'FontWeight','normal','FontSize',8.5, ...
          'HorizontalAlignment','left','Units','normalized','Position',[0 1.02 0]);

    % ---- in-plot key -----------------------------------------------------
    text(ax,0 ,0.15,max(Gb)+0.22,'$\Gamma_{\rm b}$','Interpreter','latex', ...
         'Color',GRN,'FontSize',8);
    text(ax,TE,0.15,max(Ga)+0.24,'$\Gamma_{\rm a}$','Interpreter','latex', ...
         'Color',GRN,'FontSize',8);
    text(ax,0 ,-1.05,-1.20,'$\Sigma_{\rm b}$','Interpreter','latex', ...
         'Color',BLU,'FontSize',8);
    text(ax,TE,-1.28,-1.32,'$\Sigma_{\rm a}$','Interpreter','latex', ...
         'Color',BLU,'FontSize',8);
    text(ax,0.1,r(1)*cos(q(1))+0.15,r(1)*sin(q(1))+0.42,'$X_{0}$', ...
         'Interpreter','latex','FontSize',8);
    text(ax,P.tsw,0.75,1.44,'switch','FontSize',7,'Color',[.3 .3 .3]);
    if ~isempty(bInner)
        text(ax,TE,0.95,-0.55,'$r=b$','Interpreter','latex','Color',ORA,'FontSize',8);
    end

    lg = legend([hTip hSur],{'tips','survives'},'Location','northwest','FontSize',7.5);
    set(lg,'Box','off');
    try, lg.ItemTokenSize = [12 6]; catch, end %#ok<CTCH>
end

% ---- editable MATLAB figure, plus a fully vector PDF --------------------
if exist('savefig','file')
    savefig(fig,'fig2_events3d.fig');
else
    hgsave(fig,'fig2_events3d.fig');
end
if exist('exportgraphics','file')
    exportgraphics(fig,'fig2_events3d.pdf','ContentType','vector');
else
    set(fig,'PaperUnits','inches','PaperSize',[7.2 3.6], ...
            'PaperPosition',[0 0 7.2 3.6]);
    print(fig,'-dpdf','-painters','fig2_events3d.pdf');
end
fprintf('wrote fig2_events3d.fig and fig2_events3d.pdf\n');
end

% ========================================================= local functions
function ring(ax,tt,th,rr,col,ls,lw)
%RING  A closed loop drawn in the plane at a fixed time.
plot3(ax,tt+0*th,rr.*cos(th),rr.*sin(th),'Color',col,'LineStyle',ls, ...
      'LineWidth',lw,'HandleVisibility','off');
end

function v = rfield(r,th,kap,fixed,R,P)
%RFIELD  rdot = -kap r prod(r - fixed) (r - rho(th)).
rho = R + P.a*cos(th - P.thc);
p   = kap*r;
for c = fixed, p = p.*(r - c); end
v = -p.*(r - rho);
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

function [t,r,q] = runEvent(th0,kap,fpre,fpost,P,TE,SOLVER)
%RUNEVENT  Start on Gamma_b, ride it to t = tsw, then switch permanently.
%   Integrated in two stages so the solver never steps over the switch.
[thg,G] = frozenCycle(kap,fpre,P.Rb,P,SOLVER);
r0   = interp1(thg,G,mod(th0,2*pi));
opts = odeset('RelTol',1e-10,'AbsTol',1e-12);

t1 = linspace(0,P.tsw,3000).';
[~,r1] = SOLVER(@(t,y) rfield(y,th0+P.om*t,kap,fpre ,P.Rb,P),t1,r0    ,opts);
t2 = linspace(P.tsw,TE,6000).';
[~,r2] = SOLVER(@(t,y) rfield(y,th0+P.om*t,kap,fpost,P.Ra,P),t2,r1(end),opts);

t = [t1(1:end-1); t2];  r = [r1(1:end-1); r2];  q = th0 + P.om*t;
end
