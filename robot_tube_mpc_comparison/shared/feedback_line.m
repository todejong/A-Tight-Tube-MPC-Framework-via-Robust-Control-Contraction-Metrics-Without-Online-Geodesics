function u = feedback_line(xbar, ubar, x, K_fun, r, w)
% Applied input along the straight line gamma(s) = xbar + s (x - xbar) (the geodesic for a constant metric):
%   u = ubar + int_0^1 K(gamma(s)) gamma'(s) ds = ubar + (int_0^1 K(gamma(s)) ds) (x - xbar)
% Clenshaw-Curtis nodes r and weights w on [0,1] (clencurt.m of Zhao et al., robust_ccm_tube/utilities). SAME function for all schemes.
dx = x - xbar;
Kint = w(1)*K_fun(xbar + r(1)*dx);
for q = 2:numel(r), Kint = Kint + w(q)*K_fun(xbar + r(q)*dx); end
u = ubar + Kint*dx;
end
