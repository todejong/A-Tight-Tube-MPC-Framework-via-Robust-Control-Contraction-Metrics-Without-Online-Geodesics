function C_ip = curve_propagate(G, dG, Gu, w_prev, CV)
% Propagated curve through the nominal model at the Hermite nodes and its Hermite interpolation:
%   gamma+(s_q)  = f_hat(gamma(s_q), u(s_q)) + s_q w_prev                 (53)
%   gamma+'(s_q) = (A(gamma(s_q)) + B K(gamma(s_q))) gamma'(s_q) + w_prev   (54)
%   C_ip = [gamma+(s_q), gamma+'(s_q)] T_bar^{-1}                         (55)
% RCCM: Algorithm 2. Higuchi-Sato: warm start of the MPC (candidate of their Theorem 2) only.
K   = K_from_WY(G(2,:), CV.Wc, CV.Yc);
Gp  = model_vec(G, Gu, CV) + w_prev.*CV.s;
dGp = [CV.a*dG(1,:) - CV.c*CV.dp_fun(G(2,:)).'.*dG(2,:) + CV.d*sum(K.*dG, 1);
       CV.Ts*dG(1,:) + dG(2,:)] + w_prev;
C_ip = [Gp, dGp]*CV.T_bar_inv;
end
