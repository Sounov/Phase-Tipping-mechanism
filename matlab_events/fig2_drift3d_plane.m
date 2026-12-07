function fig2_drift3d_plane
%FIG2_DRIFT3D_PLANE  The 3D drift figure with the drift instant drawn as a plane.
%
%   As FIG2_DRIFT3D, but the instant the input drifts is no longer a bare
%   dotted outline: it is a plane cutting the cylinder at t = 3T, carrying on
%   it the three things that decide the outcome --
%
%       * the circle r = h_a, the basin boundary the system is about to have;
%       * the cycle Gamma_b the state is still riding at that instant, with
%         its sensitive arc drawn thick;
%       * a marker at the state itself.
%
%   Read together they make the point the time series cannot: at the moment of
%   the drift the state sits ON the sensitive arc, already inside the circle
%   that is about to become the boundary, so it is lost before it has moved.
%   The run started at a safe phase is marked on the same plane, outside that
%   circle, for contrast.
%
%     (a) two-attractor model   rdot = -kap r (r-h)(r-rho)
%     (b) three-cycle model     rdot = -kap r (r-b)(r-h)(r-rho)
%
%   rho(th) = R + a cos(th - th_c), thdot = omega, and the input is carried
%   from (R_b,h_b) = (1.00,0.65) to (R_a,h_a) = (1.30,0.92) by a smooth
%   S-shaped drift centred on t = 3T,
%
%       s(t) = 0.5*(1 + tanh((t - 3T)/tau)),
%
%   reported through its 10-90 per cent rise time t_d = 2.1972*tau.
%
%   Because 3T is a whole number of revolutions, the phase at the drift is the
%   phase the run started from, so the marker lands on the arc at exactly the
%   launch phase.  Nothing is fitted: the arc is computed here, by testing
%   which phases finish the drift below h_a.
%
%   -------------------------------------------------------------------------
%   TRANSLUCENT (below) decides how the plane is drawn, and it is a real
%   trade-off, not a cosmetic one:
%
%     true  -- a translucent disc.  Looks like a plane, but ANY FaceAlpha < 1
%              makes exportgraphics fall back to a raster image, so the PDF
%              is a picture, not vector art.  The script then exports at 600
%              dpi so the raster is at least a good one.
%     false -- the same plane as an outline with a few spokes, fully vector,
%              and the PDF stays editable in Illustrator or Inkscape.
%
%   The .fig is editable either way; only the PDF is affected.
%   -------------------------------------------------------------------------
%
%   HOUSE STYLE (see FIGURE_STYLE.md)
%     blue   #1f77b4  before-change objects (Gamma_b, Sigma_b); the run that
%                     survives
%     red    #d62728  after-change objects  (Gamma_a, Sigma_a), and the circle
%                     r = h_a drawn on the plane
%     orange #d95f02  the sensitive arc; the run that tips
%     green  #1b9e77  the inner attracting cycle r = b
%     black           the collapsed state r = 0
%     grey   #8a8a8a  guides, here the plane itself
%     solid = attracting cycle or trajectory;  dashed = basin boundary;
%     dotted = guide.  Filled circle = a state.
%
%   Expected values (validated against an independent Python/Radau run):
%     at t_d = 0.009 T the sensitive arc is [0.5097,0.6107] in theta/2pi,
%     D = 0.101 (model 2) and [0.5175,0.6162], D = 0.099 (model 5).  At the
%     plane the tipping run sits at r = 0.9111 (model 2) and 0.9122 (model 5),
%     both below h_a = 0.92, so both are already lost.  Those are a little
%     above the cycle's own trough, 0.9072 and 0.9089, because t = 3T is the
%     CENTRE of the drift: the boundary is half way up and the amplitude has
%     begun to follow it.  The safe run is at r = 1.1062 and 1.1075 on the same
%     plane, well outside the circle.  The script prints these when it runs.
%
%   Writes fig2_drift3d_plane.fig and fig2_drift3d_plane.pdf.  No toolboxes.
%
%   GNU Octave: its ode15s is an IDA wrapper that fails on this problem.
%   Set SOLVER = @ode45 below.

SOLVER      = @ode15s;     % MATLAB: stiff solver.  Octave: use @ode45.
TRANSLUCENT = true;        % see the note above before changing this
SHOW_SAFE   = true;        % also draw the run launched from a safe phase

% ------------------------------------------------------------- house palette
BEF = [0.122 0.467 0.706];
AFT = [0.839 0.153 0.157];
FAT = [0.851 0.373 0.008];
INN = [0.106 0.620 0.467];
ANA = [0 0 0];
GUI = [0.541 0.541 0.541];

% ---------------------------------------------------------------- parameters
P.a   = 0.10;  P.thc = 0;  P.om = 2*pi;
P.Rb  = 1.00;  P.hb  = 0.65;
P.Ra  = 1.30;  P.ha  = 0.92;
P.tsw = 3;                                  % centre of the drift, units of T
TE    = 6;
RISE  = 2.1972246;
td    = 0.009;   tau = td/RISE;
P.tau = tau;
WIN   = 10;
LIM   = 1.5;                                % half-width of the box and plane

% panel, title, kappa, inner cycle (empty for model 2), sensitive, safe phase
PAN = { '(a)','two-attractor model', 60, [],   0.5620, 0.05 ;
        '(b)','three-cycle model',   90, 0.35, 0.5682, 0.05 };

fig = figure('Units','inches','Position',[1 1 7.2 3.4], ...
             'Color','w','PaperPositionMode','auto');

for k = 1:size(PAN,1)
    lab = PAN{k,1}; ttl = PAN{k,2}; kap = PAN{k,3};
    bInner = PAN{k,4}; thF = PAN{k,5}; thS = PAN{k,6};
    inner = [];
    if ~isempty(bInner), inner = bInner; end

    ax = subplot(1,2,k); hold(ax,'on'); grid(ax,'on'); box(ax,'off');

    [th,Gb] = frozenCycle(kap,[inner P.hb],P.Rb,P,SOLVER);
    [~ ,Ga] = frozenCycle(kap,[inner P.ha],P.Ra,P,SOLVER);
    arc = fatalArc(kap,inner,P,WIN,SOLVER,th,Gb);
    fprintf('%s sensitive arc = [%.4f, %.4f],  D = %.4f\n', ...
            lab, arc(1), arc(2), arc(2)-arc(1));

    % ---- the plane at the drift ------------------------------------------
    %   Drawn FIRST so everything else sits in front of it.
    if TRANSLUCENT
        nth = 121;
        [TH,RR] = meshgrid(linspace(0,2*pi,nth), [0 LIM]);
        surf(ax, P.tsw*ones(size(TH)), RR.*cos(TH), RR.*sin(TH), ...
             'FaceColor',[0.80 0.80 0.80], 'FaceAlpha',0.16, ...
             'EdgeColor','none', 'HandleVisibility','off');
    else
        ring(ax,P.tsw,th,LIM+0*th,GUI,'-',0.7);          % rim of the plane
        for sp = 0:pi/4:(2*pi-0.01)                      % a few spokes
            plot3(ax,[P.tsw P.tsw],[0 LIM*cos(sp)],[0 LIM*sin(sp)], ...
                  ':','Color',GUI,'LineWidth',0.4,'HandleVisibility','off');
        end
    end

    % ---- what the plane carries ------------------------------------------
    %   the boundary the system is about to have ...
    ring(ax,P.tsw,th,P.ha+0*th,AFT,'--',1.2);
    %   ... the cycle the state is still on, with its sensitive arc ...
    ring(ax,P.tsw,th,Gb,BEF,'-',1.0);
    m = th >= arc(1)*2*pi & th <= arc(2)*2*pi;
    plot3(ax,P.tsw+0*th(m),Gb(m).*cos(th(m)),Gb(m).*sin(th(m)), ...
          '-','Color',FAT,'LineWidth',3.0,'HandleVisibility','off');

    % ---- frozen objects on the two end faces -----------------------------
    ring(ax,0 ,th,Gb            ,BEF,'-' ,1.5);
    ring(ax,0 ,th,P.hb+0*th     ,BEF,'--',1.1);
    ring(ax,TE,th,Ga            ,AFT,'-' ,1.5);
    ring(ax,TE,th,P.ha+0*th     ,AFT,'--',1.1);
    if isempty(inner)
        plot3(ax,[0 TE],[0 0],[0 0],':','Color',ANA,'LineWidth',0.9, ...
              'HandleVisibility','off');
    else
        ring(ax,0 ,th,bInner+0*th,INN,'-',1.2);
        ring(ax,TE,th,bInner+0*th,INN,'-',1.2);
    end

    % ---- the runs, and where each one sits on the plane -------------------
    hS = [];
    if SHOW_SAFE
        [t,r,q] = driftRun(thS*2*pi,kap,inner,P,TE,SOLVER,th,Gb);
        hS = plot3(ax,t,r.*cos(q),r.*sin(q),'-','Color',BEF,'LineWidth',0.95);
        markOnPlane(ax,t,r,q,P.tsw,BEF);
    end
    [t,r,q] = driftRun(thF*2*pi,kap,inner,P,TE,SOLVER,th,Gb);
    hT = plot3(ax,t,r.*cos(q),r.*sin(q),'-','Color',FAT,'LineWidth',0.95);
    rF = markOnPlane(ax,t,r,q,P.tsw,FAT);
    fprintf('    at the drift the tipping run is at r = %.4f (h_a = %.2f)\n', ...
            rF, P.ha);

    % ---- axes ------------------------------------------------------------
    xlim(ax,[0 TE]); ylim(ax,[-LIM LIM]); zlim(ax,[-LIM LIM]);
    set(ax,'XTick',0:2:TE,'XTickLabel',{'0','2T','4T','6T'}, ...
           'YTick',[-1 0 1],'ZTick',[-1 0 1],'FontSize',7);
    xlabel(ax,'$t$','Interpreter','latex');
    ylabel(ax,'$r\cos\theta$','Interpreter','latex');
    zlabel(ax,'$r\sin\theta$','Interpreter','latex');
    view(ax,-62,15); pbaspect(ax,[2.1 1 1]);
    title(ax,[lab ' ' ttl],'FontWeight','normal','FontSize',8.5, ...
          'HorizontalAlignment','left','Units','normalized','Position',[0 1.02 0]);

    text(ax,0 ,0.15,max(Gb)+0.25,'$\Gamma_{\rm b}$','Interpreter','latex', ...
         'Color',BEF,'FontSize',8);
    text(ax,TE,0.15,max(Ga)+0.26,'$\Gamma_{\rm a}$','Interpreter','latex', ...
         'Color',AFT,'FontSize',8);
    text(ax,0 ,-1.05,-1.22,'$\Sigma_{\rm b}$','Interpreter','latex', ...
         'Color',BEF,'FontSize',8);
    text(ax,TE,-1.30,-1.34,'$\Sigma_{\rm a}$','Interpreter','latex', ...
         'Color',AFT,'FontSize',8);
    text(ax,P.tsw,0.60,LIM-0.04,'the drift','FontSize',7,'Color',GUI);
    text(ax,P.tsw,-1.42,-1.30,'$r=h_{\rm a}$','Interpreter','latex', ...
         'Color',AFT,'FontSize',7.5);

    if SHOW_SAFE
        lg = legend(ax,[hT hS],{'tips','survives'},'FontSize',7.2, ...
                    'Orientation','horizontal','Location','north');
    else
        lg = legend(ax,hT,{'tips'},'FontSize',7.2,'Location','north');
    end
    set(lg,'Box','off');
    try, lg.ItemTokenSize = [12 6]; catch, end %#ok<CTCH>
end

% ---- export ------------------------------------------------------------
if exist('savefig','file'), savefig(fig,'fig2_drift3d_plane.fig');
else,                       hgsave(fig,'fig2_drift3d_plane.fig'); end
if exist('exportgraphics','file')
    if TRANSLUCENT
        exportgraphics(fig,'fig2_drift3d_plane.pdf','Resolution',600);
        fprintf(['NOTE: the translucent plane forces a raster PDF; it was ' ...
                 'written at 600 dpi.\n      Set TRANSLUCENT = false for a ' ...
                 'vector PDF.\n']);
    else
        exportgraphics(fig,'fig2_drift3d_plane.pdf','ContentType','vector');
    end
else
    set(fig,'PaperUnits','inches','PaperSize',[7.2 3.4], ...
            'PaperPosition',[0 0 7.2 3.4]);
    print(fig,'-dpdf','-painters','fig2_drift3d_plane.pdf');
end
fprintf('wrote fig2_drift3d_plane.fig and fig2_drift3d_plane.pdf\n');
end

% ========================================================= local functions
function rr = markOnPlane(ax,t,r,q,tsw,col)
%MARKONPLANE  Put a filled marker where a run meets the plane.
[~,i] = min(abs(t - tsw));
rr = r(i);
plot3(ax,t(i),r(i)*cos(q(i)),r(i)*sin(q(i)),'o','Color',col, ...
      'MarkerFaceColor',col,'MarkerSize',4.2,'HandleVisibility','off');
end

function ring(ax,tt,th,rr,col,ls,lw)
%RING  A closed loop drawn in the plane at a fixed time.
plot3(ax,tt+0*th,rr.*cos(th),rr.*sin(th),'Color',col,'LineStyle',ls, ...
      'LineWidth',lw,'HandleVisibility','off');
end

function s = sfrac(t,P)
s = 0.5*(1 + tanh((t - P.tsw)/P.tau));
end

function v = rfield(r,th,kap,fixed,R,P)
rho = R + P.a*cos(th - P.thc);
p   = kap*r;
for c = fixed, p = p.*(r - c); end
v = -p.*(r - rho);
end

function v = driftField(t,r,th0,kap,inner,P)
s = sfrac(t,P);
v = rfield(r,th0+P.om*t,kap,[inner P.hb+s*(P.ha-P.hb)], ...
           P.Rb+s*(P.Ra-P.Rb),P);
end

function [th,G] = frozenCycle(kap,fixed,R,P,SOLVER)
f    = @(t,y) rfield(y,t,kap,fixed,R,P)/P.om;
opts = odeset('RelTol',1e-11,'AbsTol',1e-13);
[~,y1] = SOLVER(f,[0 8*2*pi],R,opts);
th     = linspace(0,2*pi,901).';
[~,G]  = SOLVER(f,th,y1(end),opts);
G = G(:);
end

function [t,r,q] = driftRun(th0,kap,inner,P,TE,SOLVER,thg,G)
r0 = interp1(thg,G,mod(th0,2*pi));
opts = odeset('RelTol',1e-10,'AbsTol',1e-12,'MaxStep',0.3*P.tau);
t    = linspace(0,TE,9000).';
[~,r] = SOLVER(@(tt,y) driftField(tt,y,th0,kap,inner,P),t,r0,opts);
r = r(:);  q = th0 + P.om*t;
end

function g = endMargin(th0,kap,inner,P,WIN,SOLVER,thg,G)
t0 = P.tsw - WIN*P.tau;  t1 = P.tsw + WIN*P.tau;
r0 = interp1(thg,G,mod(th0+P.om*t0,2*pi));
opts = odeset('RelTol',1e-10,'AbsTol',1e-12,'MaxStep',0.3*P.tau);
[~,r] = SOLVER(@(tt,y) driftField(tt,y,th0,kap,inner,P),[t0 t1],r0,opts);
g = r(end) - P.ha;
end

function arc = fatalArc(kap,inner,P,WIN,SOLVER,thg,G)
%FATALARC  The two phases at which the drifted cycle crosses h_a.
N  = 72;
ph = linspace(0,2*pi,N+1); ph(end) = [];
v  = zeros(1,N);
for j = 1:N
    v(j) = endMargin(ph(j),kap,inner,P,WIN,SOLVER,thg,G);
end
if all(v > 0), arc = [0 0]; return, end
roots = [];
for j = 1:N
    jj = mod(j,N) + 1;
    if v(j)*v(jj) < 0
        lo = ph(j); hi = ph(j) + 2*pi/N; flo = v(j);
        for it = 1:20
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
