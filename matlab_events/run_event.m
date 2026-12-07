function [t, r] = run_event(P, c1, c2, thg, Gb, th_sw, t_end, ts, tau, shock, t_shock)
%RUN_EVENT  One event: ride Gamma(p1), switch, optionally restore and shock.
%
%   c1 = [R hm] before the switch, c2 = [R hm] after.
%   thg,Gb   base attractor of the frozen system at c1 (from gamma_pt).
%   th_sw    the phase the state is to have AT the switch.
%   ts       switching time.  tau = [] for a permanent switch, otherwise the
%            input returns to c1 at ts+tau.
%   shock,t_shock   optional additive kick (use [] for none).
%
% The run is split into segments on which the configuration is CONSTANT, so
% each segment is an ordinary autonomous-in-parameter integration.

if nargin <  9, tau     = []; end
if nargin < 10, shock   = []; end
if nargin < 11, t_shock = []; end

th0 = mod(th_sw - P.omega*ts, 2*pi);         % phase at t = 0
r0  = interp1(thg, Gb, th0, 'linear');

bp = [0 ts t_end];
if ~isempty(tau),     bp(end+1) = ts + tau; end
if ~isempty(t_shock), bp(end+1) = t_shock;  end
bp = unique(bp);
bp = bp(bp <= t_end);

opts = odeset('RelTol',1e-10,'AbsTol',1e-12);
t = []; r = []; cur = r0;

for k = 1:numel(bp)-1
    ta = bp(k); tb = bp(k+1);
    tm = 0.5*(ta+tb);                        % midpoint decides the config
    if tm < ts || (~isempty(tau) && tm >= ts+tau)
        c = c1;
    else
        c = c2;
    end
    f  = @(tt,yy) rdot_pt(yy, th0 + P.omega*tt, P, c(1), c(2));
    tg = linspace(ta, tb, max(3, round(3000*(tb-ta)/t_end)));
    [tt,yy] = ode45(f, tg, cur, opts);
    t = [t; tt(:)]; r = [r; yy(:)];
    cur = yy(end);
    if ~isempty(t_shock) && abs(tb - t_shock) < 1e-12
        cur = cur + shock;
    end
end
end
