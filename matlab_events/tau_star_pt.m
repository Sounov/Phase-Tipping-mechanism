function ts_crit = tau_star_pt(P, c1, c2, thg, Gb, th_sw, ts, nit)
%TAU_STAR_PT  Critical duration of the switch at one phase, by bisection.
%   Below it the trajectory re-enters the basin (a rescue event); above it,
%   it is lost.  The test is whether r ends below the restored boundary c1(2).
if nargin < 8, nit = 24; end
lo = 0; hi = 3;
for k = 1:nit
    mid = 0.5*(lo+hi);
    [~, r] = run_event(P, c1, c2, thg, Gb, th_sw, ts+20, ts, mid);
    if r(end) < c1(2), hi = mid; else, lo = mid; end
end
ts_crit = 0.5*(lo+hi);
end
