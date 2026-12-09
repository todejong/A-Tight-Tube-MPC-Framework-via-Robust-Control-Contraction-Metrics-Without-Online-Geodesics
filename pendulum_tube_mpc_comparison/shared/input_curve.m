function Gu = input_curve(C, ubar, uk, CV)
% Input curve (26b), evaluated by (56a), at the Hermite nodes s_q: u(s_q) = u_bar + s_q int_0^1 K(gamma(r s_q)) gamma'(r s_q) dr,
% with the same inner quadrature (r_u, w_u) as feedback_input. The last node s = 1 is u_k itself.
% Needed by the propagation (RCCM, Algorithm 2; Higuchi-Sato: warm start only).
g = C*CV.T_ss;   dg = C*CV.Td_ss;
K = K_from_WY(g(2,:), CV.Wc, CV.Yc);
integ = reshape(sum(K.*dg, 1), CV.Nr, CV.Nq-1);              % (i, q): K(gamma(r_i s_q)) gamma'(r_i s_q)
Gu = [ubar + CV.s(1:end-1).*(CV.w_u*integ), uk];
end
