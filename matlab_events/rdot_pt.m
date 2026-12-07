function v = rdot_pt(r, th, P, R, hm)
%RDOT_PT  Radial field of either model.
%   P.model = 'two'   :  v =  kappa r (r-h) (rho - r)
%   P.model = 'three' :  v = -kappa r (r-b) (r-m) (r - rho)
%   rho(th) = R + a cos(th - theta_c);  hm is h (two) or m (three).
rho = R + P.a*cos(th - P.theta_c);
if strcmp(P.model,'two')
    v =  P.kappa * r .* (r - hm) .* (rho - r);
else
    v = -P.kappa * r .* (r - P.b) .* (r - hm) .* (r - rho);
end
end
