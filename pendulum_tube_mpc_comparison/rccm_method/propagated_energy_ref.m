function E_p = propagated_energy_ref(C_prev, ubar_prev, u_prev, w_prev, CV)
% RCCM, accuracy check only (not timed): "exact" energy E(gamma^p_k) of the propagated curve (16) on the
% reference grid, to measure the Hermite interpolation error e_ip = |E(gamma^ip_k) - E(gamma^p_k)| / delta_max^2.
% gamma^p_k(s) = f_hat(gamma_{k-1}(s), gamma^u_{k-1}(s)) + s w_prev is evaluated at the reference nodes, with
%   gamma_{k-1}(s)   = C_prev T(s)                                       (feedback curve at time k-1)
%   gamma^u_{k-1}(s) = u_bar + s int_0^1 K(gamma(r s)) gamma'(r s) dr    (input curve (26b), reference quadrature)
%   gamma^p_k'(s)    = (A + B K) gamma_{k-1}'(s) + w_prev                (same formula as curve_propagate)
% Same reference grid as E_ref (setup_curves); the last node s = 1 uses the applied input u_{k-1}, as input_curve.
persistent P
if isempty(P) || P.N_gamma ~= CV.N_gamma
    N_ref        = max(128, 4*CV.N_gamma);           % same reference grid as setup_curves
    [s, w]       = clencurt(N_ref);
    [r, wr]      = clencurt(N_ref);                  % inner quadrature of the input curve
    P.N_gamma    = CV.N_gamma;
    P.s = s(:).';  P.w = w(:).';  P.wr = wr(:).';
    P.Ns = numel(P.s);  P.Nr = numel(r);
    ss           = reshape(r(:)*P.s(1:end-1), 1, []);   % column (q-1)*Nr + i = r_i s_q
    [P.T, P.Td]       = cheb_basis(P.s, CV.N_gamma);
    [P.T_ss, P.Td_ss] = cheb_basis(ss, CV.N_gamma);
end
% feedback curve gamma_{k-1} and its input curve gamma^u_{k-1} at the reference nodes
G   = C_prev*P.T;   dG = C_prev*P.Td;
g   = C_prev*P.T_ss;   dg = C_prev*P.Td_ss;
Ki  = K_from_WY(g(2,:), CV.Wc, CV.Yc);
integ = reshape(sum(Ki.*dg, 1), P.Nr, P.Ns-1);
Gu  = [ubar_prev + P.s(1:end-1).*(P.wr*integ), u_prev];
% propagated curve and its derivative at the reference nodes
K   = K_from_WY(G(2,:), CV.Wc, CV.Yc);
Gp  = model_vec(G, Gu, CV) + w_prev.*P.s;
dGp = [CV.a*dG(1,:) - CV.c*CV.dp_fun(G(2,:)).'.*dG(2,:) + CV.d*sum(K.*dG, 1);
       CV.Ts*dG(1,:) + dG(2,:)] + w_prev;
% energy from the node values: curve_energy with T = [I; 0], Td = [0; I] picks Gp and dGp
M   = P.Ns;
E_p = curve_energy([Gp, dGp], [eye(M); zeros(M)], [zeros(M); eye(M)], P.w, CV);
end
