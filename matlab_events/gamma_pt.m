function [th, G] = gamma_pt(P, R, hm, n)
%GAMMA_PT  The base attractor Gamma of one frozen configuration.
%   Settle for 20 revolutions, then record exactly one on a uniform grid
%   in theta (theta = omega*t, theta(0) = 0).
if nargin < 4, n = 1441; end
T    = 2*pi/P.omega;
f    = @(t,y) rdot_pt(y, P.omega*t, P, R, hm);
opts = odeset('RelTol',1e-10,'AbsTol',1e-12);
[~,y] = ode45(f, [0 20*T], R, opts);
tg    = linspace(0, T, n);
[~,Y] = ode45(f, tg, y(end), opts);
th = (P.omega*tg).';
G  = Y(:);
end
