function u = feedback_input(C, ubar, CV)
% Applied input u_k = u_bar + int_0^1 K(gamma(r)) gamma'(r) dr along the feedback curve gamma(s) = C T(s).
% SAME function for both schemes: RCCM (26b), (56b) with the rule-based curve, T3 (14) with the minimizing geodesic.
% Quadrature: 2 N_w + 1 Clenshaw-Curtis nodes r_u, exact for constant K (integrand degree N_gamma - 1 = 2 N_w).
g = C*CV.T_u;   dg = C*CV.Td_u;
K = K_from_WY(g(2,:), CV.Wc, CV.Yc);
u = ubar + sum(CV.w_u .* sum(K.*dg, 1));
end
