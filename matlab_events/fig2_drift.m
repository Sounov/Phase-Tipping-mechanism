function fig2_drift
%FIG2_DRIFT  Fig. 2: phase tipping under a smooth parameter drift.
%
%   The input is carried from (R_b,h_b) = (1.00,0.65) to
%   (R_a,h_a) = (1.30,0.92) by a smooth S-shaped drift centred on t = 3T,
%
%       s(t) = 0.5*(1 + tanh((t - 3T)/tau)),
%       R(t) = R_b + s (R_a - R_b),   h(t) = h_b + s (h_a - h_b),
%
%   with the drift reported through its 10-90 per cent rise time
%   t_d = 2.1972*tau, which is what the paper quotes.
%
%     (a),(b)  one drift rate, two phases: sensitive (orange) and safe (blue)
%     (c),(d)  one phase, two drift rates straddling the critical rise time
%
%   (a),(c) are model (2), rdot = -kap r (r-h)(r-rho);
%   (b),(d) are model (5), rdot = -kap r (r-b)(r-m)(r-rho);
%   rho(theta) = R + a cos(theta - theta_c) and thetadot = omega.
%
%   HOUSE STYLE (same in every figure of the paper)
%     blue   #1f77b4  before-change objects; the run that survives
%     red    #d62728  after-change objects
%     orange #d95f02  the fatal arc; the run that tips
%     green  #1b9e77  the inner attracting cycle r = b
%     black           closed form / analytic curves, and the boundary Sigma(t)
%     grey   #8a8a8a  guides (the event time, reference levels)
%     solid = attracting cycle or trajectory;  dashed = basin boundary;
%     dotted = guide.  Open circle = arc endpoint; filled circle = initial
%     condition or working point; filled triangle = a cutoff.
%
%   Expected values (validated against an independent Python/Radau run):
%     critical rise time t_d* = 0.0138 T (model 2), 0.0140 T (model 5);
%     in units of the amplitude relaxation time, mu_Gamma t_d* = 0.290, 0.286.
%     At t_d = 0.009 T the fatal arc is [0.5097,0.6107] in theta/2pi, D=0.101
%     (model 2) and [0.5175,0.6162], D=0.099 (model 5).  At t_d = 0.020 T no
%     phase tips in either model.
%
%   Writes fig2_drift.fig (editable) and fig2_drift.pdf (fully vector).
%   No toolboxes required.
%
%   GNU Octave: its ode15s is an IDA wrapper that fails on this problem.
%   Set SOLVER = @ode45 below.

SOLVER = @ode15s;          % MATLAB: stiff solver.  Octave: use @ode45.

% ------------------------------------------------------------- house palette
BEF = [0.122 0.467 0.706];      % before / survives
AFT = [0.839 0.153 0.157];      % after              (unused here, kept for
FAT = [0.851 0.373 0.008];      % fatal / tips        a common colour block)
INN = [0.106 0.620 0.467];      % inner cycle r = b
ANA = [0 0 0];                  % analytic; the boundary Sigma(t)
GUI = [0.541 0.541 0.541];      % guides
%#ok<*NASGU>

% ---------------------------------------------------------------- parameters
P.a = 0.10;  P.thc = 0;  P.om = 2*pi;
P.Rb = 1.00; P.hb = 0.65;
P.Ra = 1.30; P.ha = 0.92;
P.tsw = 3;                      % centre of the drift, in units of T
TE = 6;                         % end of the window, in units of T
RISE = 2.1972246;               % t_d = RISE * tau
tdF = 0.009;  tdS = 0.020;      % the two rise times shown
tauF = tdF/RISE;  tauS = tdS/RISE;
YMAX = 2.10;

% panel, model, kappa, inner cycle (empty for model 2), sensitive phase, mode
PAN = { '(a)','model (2)', 60, [],   0.5620, 'phase' ;
        '(b)','model (5)', 90, 0.35, 0.5682, 'phase' ;
        '(c)','model (2)', 60, [],   0.5620, 'rate'  ;
        '(d)','model (5)', 90, 0.35, 0.5682, 'rate'  };

fig = figure('Units','inches','Position',[1 1 7.0 4.6], ...
             'Color','w','PaperPositionMode','auto');

for k = 1:size(PAN,1)
    lab = PAN{k,1}; mdl = PAN{k,2}; kap = PAN{k,3};
    bInner = PAN{k,4}; thF = PAN{k,5}; mode = PAN{k,6};

    if strcmp(mode,'phase')
        runs = { thF, tauF, FAT, 'sensitive phase' ;
                 0.05, tauF, BEF, 'safe phase' };
        ttl = sprintf('%s %s: one drift, t_d = 0.009 T, two phases', lab, mdl);
    else
        runs = { thF, tauF, FAT, 't_d = 0.009 T  tips' ;
                 thF, tauS, BEF, 't_d = 0.020 T  survives' };
        ttl = sprintf('%s %s: one phase, two drift rates', lab, mdl);
    end

    ax = subplot(2,2,k); hold(ax,'on'); box(ax,'off');

    T = cell(1,2); R = cell(1,2);
    for j = 1:2
        [T{j},R{j}] = driftRun(runs{j,1}*2*pi, runs{j,2}, kap, bInner, P, TE, SOLVER);
    end

    % ---- basin boundary Sigma(t): dashed ---------------------------------
    if strcmp(mode,'phase')
        plot(ax,T{1},sigma(T{1},tauF,P),'--','Color',ANA,'LineWidth',0.85, ...
             'HandleVisibility','off');
    else
        for j = 1:2
            plot(ax,T{j},sigma(T{j},runs{j,2},P),'--','Color',runs{j,3}, ...
                 'LineWidth',0.85,'HandleVisibility','off');
        end
    end

    % ---- trajectories: solid ---------------------------------------------
    h = cell(1,2);          % cell, not a double array: handles are objects
    for j = 1:2
        h{j} = plot(ax,T{j},R{j},'-','Color',runs{j,3},'LineWidth',1.0);
        plot(ax,T{j}(1),R{j}(1),'o','Color',runs{j,3}, ...
             'MarkerFaceColor',runs{j,3},'MarkerSize',2.6,'HandleVisibility','off');
    end
    if ~isempty(bInner)
        plot(ax,[0 TE],[bInner bInner],'-','Color',INN,'LineWidth',1.0, ...
             'HandleVisibility','off');
    end
    plot(ax,[P.tsw P.tsw],[0 1.42],':','Color',GUI,'LineWidth',0.6, ...
         'HandleVisibility','off');

    % ---- axes -------------------------------------------------------------
    xlim(ax,[0 TE]); ylim(ax,[0 YMAX]);
    set(ax,'XTick',0:TE,'XTickLabel',{'0','T','2T','3T','4T','5T','6T'}, ...
           'YTick',[0 0.5 1.0 1.5],'FontSize',7.6,'TickDir','out','LineWidth',0.65);
    xlabel(ax,'$t$','Interpreter','latex');
    ylabel(ax,'$r$','Interpreter','latex');
    title(ax,ttl,'FontWeight','normal','FontSize',8, ...
          'HorizontalAlignment','left','Units','normalized','Position',[0 1.02 0]);
    lg = legend(ax,[h{:}],runs(:,4),'Location','southwest','FontSize',6.4, ...
                'Orientation','horizontal');
    set(lg,'Box','off');
    try, lg.ItemTokenSize = [12 6]; catch, end %#ok<CTCH>

    text(ax,0.12,P.hb+0.045,'$\Sigma_{\rm b}$','Interpreter','latex', ...
         'Color',ANA,'FontSize',6.6);
    text(ax,5.70,P.ha+0.045,'$\Sigma_{\rm a}$','Interpreter','latex', ...
         'Color',ANA,'FontSize',6.6);
    if ~isempty(bInner)
        text(ax,0.12,bInner+0.05,'$r=b$','Interpreter','latex', ...
             'Color',INN,'FontSize',6.6);
    end

    % ---- inset on the drift window ---------------------------------------
    pp  = get(ax,'Position');
    ins = axes('Parent',fig,'Position', ...
               [pp(1)+0.215*pp(3), pp(2)+0.665*pp(4), 0.425*pp(3), 0.295*pp(4)]);
    hold(ins,'on'); box(ins,'off');
    for j = 1:2
        m = T{j} > 2.964 & T{j} < 3.046;
        if strcmp(mode,'phase'), c = ANA; else, c = runs{j,3}; end
        plot(ins,T{j}(m),sigma(T{j}(m),runs{j,2},P),'--','Color',c,'LineWidth',0.85);
        plot(ins,T{j}(m),R{j}(m),'-','Color',runs{j,3},'LineWidth',1.0);
    end
    plot(ins,[3.018 3.038],[0.651 0.651],'-','Color',ANA,'LineWidth',0.8);
    text(ins,3.028,0.665,'0.02 T','FontSize',5.6,'HorizontalAlignment','center');
    xlim(ins,[2.964 3.046]); ylim(ins,[0.62 0.96]);
    set(ins,'XTick',3.0,'XTickLabel',{'3T'}, ...
            'YTick',[P.hb P.ha],'YTickLabel',{'h_b','h_a'}, ...
            'FontSize',5.8,'TickDir','out','LineWidth',0.5);
    title(ins,'the drift','FontWeight','normal','FontSize',6.2);
end

% ---- editable MATLAB figure, plus a fully vector PDF --------------------
if exist('savefig','file'), savefig(fig,'fig2_drift.fig');
else,                       hgsave(fig,'fig2_drift.fig'); end
if exist('exportgraphics','file')
    exportgraphics(fig,'fig2_drift.pdf','ContentType','vector');
else
    set(fig,'PaperUnits','inches','PaperSize',[7.0 4.6], ...
            'PaperPosition',[0 0 7.0 4.6]);
    print(fig,'-dpdf','-painters','fig2_drift.pdf');
end
fprintf('wrote fig2_drift.fig and fig2_drift.pdf\n');
end

% ========================================================= local functions
function s = sfrac(t,tau,P)
%SFRAC  The smooth drift profile, 0 before and 1 after.
s = 0.5*(1 + tanh((t - P.tsw)/tau));
end

function S = sigma(t,tau,P)
%SIGMA  The basin boundary as a time series.
S = P.hb + sfrac(t,tau,P)*(P.ha - P.hb);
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
f    = @(t,y) rfield(y,t,kap,fixed,R,P)/P.om;
opts = odeset('RelTol',1e-11,'AbsTol',1e-13);
[~,y1] = SOLVER(f,[0 8*2*pi],R,opts);
th     = linspace(0,2*pi,901).';
[~,G]  = SOLVER(f,th,y1(end),opts);
G = G(:);
end

function [t,r] = driftRun(th0,tau,kap,bInner,P,TE,SOLVER)
%DRIFTRUN  Start on Gamma_b; the input then drifts smoothly through t = tsw.
inner   = [];
if ~isempty(bInner), inner = bInner; end
[thg,G] = frozenCycle(kap,[inner P.hb],P.Rb,P,SOLVER);
r0      = interp1(thg,G,mod(th0,2*pi));
%   MaxStep keeps the solver from stepping over the drift window, which is
%   only a hundredth of a revolution wide.
opts = odeset('RelTol',1e-10,'AbsTol',1e-12,'MaxStep',0.3*tau);
t    = linspace(0,TE,14000).';
f    = @(tt,y) rfield(y,th0+P.om*tt,kap, ...
                      [inner P.hb+sfrac(tt,tau,P)*(P.ha-P.hb)], ...
                      P.Rb+sfrac(tt,tau,P)*(P.Ra-P.Rb),P);
[~,r] = SOLVER(f,t,r0,opts);
r = r(:);
end
