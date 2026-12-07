function sigma_series(M, t_end, tau, ts, col, lw)
%SIGMA_SERIES  The basin boundary as a time series: it steps up when the
%   input is switched and back down when the input is restored.
%   tau = [] for a permanent switch.
if nargin < 6, lw = 1.4; end
Sb = M.c1(2);  Sa = M.c2(2);
if isempty(tau)
    t = [0 ts ts t_end];          s = [Sb Sb Sa Sa];
else
    t = [0 ts ts ts+tau ts+tau t_end];
    s = [Sb Sb Sa Sa Sb Sb];
end
plot(t, s, '--', 'Color', col, 'LineWidth', lw)
end
