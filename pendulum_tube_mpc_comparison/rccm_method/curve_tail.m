function C_tail = curve_tail(C_k, eta, CV)
% RCCM, tail of the initialization curve from eta to 1 (25), Appendix B: gamma_tail(s) = gamma_k(phi(s)),
% phi(s) = eta + s (1 - eta), by Hermite interpolation at the Hermite nodes (exact: same degree).
phi = eta + CV.s*(1 - eta);
[T_phi, Td_phi] = cheb_basis(phi, CV.N_gamma);
C_tail = [C_k*T_phi, (1 - eta)*C_k*Td_phi]*CV.T_bar_inv;
end
