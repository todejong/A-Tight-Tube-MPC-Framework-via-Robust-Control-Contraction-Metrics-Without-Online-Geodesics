function E = curve_energy(C, T, Td, w, CV)
% Riemannian energy E(gamma) = sum_q w_q gamma'(s_q)' M(gamma(s_q)) gamma'(s_q), M = W^{-1}, of the curve
% gamma(s) = C T(s) on the quadrature grid (T, Td, w). Same value as RiemannEnergy of Zhao et al., vectorized.
% The grid is chosen by the caller: CV.Tm/CV.Tdm/CV.w (Hermite nodes, RCCM), CV.Tg/CV.Tdg/CV.w_g (geodesic
% grid, Higuchi-Sato) or CV.T_ref/CV.Td_ref/CV.w_ref (reference grid, accuracy only).
% Works for numeric C and for symbolic CasADi C (initial condition of T3, [26, (18e)]).
g   = C*T;   dg = C*Td;   th = g(2,:);
W11 = CV.Wc{1,1}(th) + 0*th;   W12 = CV.Wc{1,2}(th) + 0*th;   W22 = CV.Wc{2,2}(th) + 0*th;
E = ((W22.*dg(1,:).^2 - 2*W12.*dg(1,:).*dg(2,:) + W11.*dg(2,:).^2) ./ (W11.*W22 - W12.^2)) * w(:);
end
