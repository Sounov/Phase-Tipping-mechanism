%% EVENTS_FIG  Prototypical tipping and rescue events in the two models.
%
% Four panels.  The state rides the base attractor Gamma(p1) for three
% revolutions, so the oscillation before the event is visible, and the input
% is switched at t = 3T.
%
%   (a),(b)  a permanent switch, at a basin-unstable and a basin-stable phase
%   (c),(d)  a switch of finite duration, just below and just above the
%            critical duration tau* at the same basin-unstable phase
%
% The basin boundary is drawn as a time series Sigma(t): it steps up when the
% input does and back down when the input is restored.  In (c),(d) the two
% runs have different durations, so each carries its own Sigma(t), drawn in
% the colour of that run.
%
% Needs rdot_pt.m, gamma_pt.m, run_event.m, tau_star_pt.m, panel_frame.m,
% sigma_series.m, swmark.m, panel_pos.m in the same folder.
% Runs in MATLAB and in GNU Octave.

clear; close all; clc

%% ---------------------------------------------------------- parameters
TS = 3.0;                                  % the switch happens here

A.model='two';   A.a=0.10; A.theta_c=0; A.kappa=60; A.omega=2*pi;
A.c1=[1.00 0.65]; A.c2=[1.30 0.92];        % (R,h) before -> after

B.model='three'; B.a=0.10; B.theta_c=0; B.kappa=90; B.omega=2*pi; B.b=0.35;
B.c1=[1.00 0.65]; B.c2=[1.30 0.92];        % (R,m) before -> after

%% ------------------------------------- base attractors and fatal arcs
[thA, GAb] = gamma_pt(A, A.c1(1), A.c1(2));
[thB, GBb] = gamma_pt(B, B.c1(1), B.c1(2));

kA = find(GAb < A.c2(2));  g1A = thA(kA(1));  g2A = thA(kA(end));
kB = find(GBb < B.c2(2));  g1B = thB(kB(1));  g2B = thB(kB(end));
fprintf('basin-unstable arc  A [%.4f,%.4f]   B [%.4f,%.4f]  (theta/2pi)\n', ...
        g1A/(2*pi), g2A/(2*pi), g1B/(2*pi), g2B/(2*pi));

thInA = 0.5*(g1A+g2A);  thOutA = mod(thInA+pi, 2*pi);
thInB = 0.5*(g1B+g2B);  thOutB = mod(thInB+pi, 2*pi);

%% ------------------------------------------------- the critical durations
tsA = tau_star_pt(A, A.c1, A.c2, thA, GAb, thInA, TS);
tsB = tau_star_pt(B, B.c1, B.c2, thB, GBb, thInB, TS);
fprintf('critical duration   A tau* = %.4f T    B tau* = %.4f T\n', tsA, tsB);

%% ------------------------------------------------------------- colours
CB=[0.122 0.306 0.612]; CI=[0.067 0.478 0.369];
CF=[0.910 0.463 0.173]; CK=[0.169 0.169 0.169]; CS=[0.333 0.333 0.333];

figure('Color','w','Units','inches','Position',[1 1 7.1 4.9], ...
       'PaperUnits','inches','PaperSize',[7.1 4.9],'PaperPosition',[0 0 7.1 4.9]);

%% ============================================ (a),(b) permanent switch
for j = 1:2
    if j==1, M=A; nm='(a)  model (2): permanent switch';  thin=thInA; thout=thOutA;
             thg=thA; Gb=GAb; three=false;
    else,    M=B; nm='(b)  model (5): permanent switch';  thin=thInB; thout=thOutB;
             thg=thB; Gb=GBb; three=true;
    end
    ax = axes('Position',panel_pos(j)); hold on; box on
    panel_frame(ax, M, nm, three, CI, CS)
    sigma_series(M, 6, [], TS, CS, 1.4)
    [t,r] = run_event(M, M.c1, M.c2, thg, Gb, thin,  6, TS);
    h1 = plot(t, r, 'Color', CF, 'LineWidth', 1.8);
    [t,r] = run_event(M, M.c1, M.c2, thg, Gb, thout, 6, TS);
    h2 = plot(t, r, 'Color', CB, 'LineWidth', 1.5);
    swmark(TS, 'switch', 1.47, CK)
    xlim([0 6]); xlabel('t / T')
    legend([h1 h2], {'basin-unstable phase','basin-stable phase'}, ...
           'Location','southeast','Box','off','FontSize',7.4)
end

%% ===================================== (c),(d) switch of finite duration
% The two runs differ only in tau, so each has its own basin boundary.
% Both Sigma(t) are drawn, in the colour of the run they belong to.
for j = 1:2
    if j==1, M=A; nm='(c)  model (2): switch of duration \tau'; thin=thInA;
             thg=thA; Gb=GAb; tc=tsA; three=false;
    else,    M=B; nm='(d)  model (5): switch of duration \tau'; thin=thInB;
             thg=thB; Gb=GBb; tc=tsB; three=true;
    end
    ax = axes('Position',panel_pos(2+j)); hold on; box on
    panel_frame(ax, M, nm, three, CI, CS)

    tau1 = 0.93*tc;  tau2 = 1.07*tc;
    sigma_series(M, 6, tau1, TS, CI, 1.1)        % boundary of the rescued run
    sigma_series(M, 6, tau2, TS, CF, 1.1)        % boundary of the run that tips

    [t1,r1] = run_event(M, M.c1, M.c2, thg, Gb, thin, 6, TS, tau1);
    h1 = plot(t1, r1, 'Color', CI, 'LineWidth', 1.7);
    [t2,r2] = run_event(M, M.c1, M.c2, thg, Gb, thin, 6, TS, tau2);
    h2 = plot(t2, r2, 'Color', CF, 'LineWidth', 1.7);

    swmark(TS, 'switch', 1.47, CK, 'l')
    text(TS-0.12, 1.25, sprintf('\\tau^* = %.3f T', tc), 'FontSize', 7.6, ...
         'Color', CK, 'HorizontalAlignment','right')
    xlim([0 6]); xlabel('t / T')
    legend([h1 h2], ...
      {sprintf('\\tau = %.3f T  rescued', tau1), ...
       sprintf('\\tau = %.3f T  tips',    tau2)}, ...
       'Location','southeast','Box','off','FontSize',7.4)
    fprintf('  %s  tau = %.4f T rescued, %.4f T tips\n', nm(1:3), tau1, tau2);

    % ---- inset: the two durations differ by only 0.02 T, so zoom in on the
    %      switch to separate the two boundaries and the two trajectories
    pp = panel_pos(2+j);
    ia = axes('Position',[pp(1)+0.555*pp(3) pp(2)+0.545*pp(4) ...
                          0.415*pp(3) 0.395*pp(4)]);
    hold on; box on
    sigma_series(M, 6, tau1, TS, CI, 1.1)
    sigma_series(M, 6, tau2, TS, CF, 1.1)
    plot(t1, r1, 'Color', CI, 'LineWidth', 1.5)
    plot(t2, r2, 'Color', CF, 'LineWidth', 1.5)
    xlim([TS-0.03 TS+0.40]); ylim([0.58 1.00])
    set(ia,'FontSize',6.4,'XTick',[TS TS+0.2 TS+0.4],'XTickLabel',{'3.0','3.2','3.4'}, ...
           'YTick',[0.65 0.92],'TickDir','in','LineWidth',0.6)
end

print(gcf, 'fig_events.png', '-dpng', '-r200');
print(gcf, 'fig_events.pdf', '-dpdf');
fprintf('\nwrote fig_events.pdf and fig_events.png\n');
