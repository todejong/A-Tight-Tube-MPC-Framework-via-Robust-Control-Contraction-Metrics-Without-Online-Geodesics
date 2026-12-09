function [E, grad] = geodesic_energy(c, CV)
% Higuchi-Sato, objective of the geodesic problem: energy of gamma(s) = C T(s) on the geodesic grid and its
% gradient w.r.t. c = reshape(C.', [], 1) (ordering of Zhao et al.). Same values as RiemannEnergy and
% energyGradient of Zhao et al., vectorized over the nodes (the same speed-up as curve_energy for RCCM).
%   E = sum_k w_k gs_k' M_k gs_k,  M = W^{-1},  q = M gs
%   dE/dC = 2 (q .* w) Td' + [0; -(q' dW/dtheta q) .* w] T'     (dM/dtheta = -M dW/dtheta M)
D  = CV.N_gamma;
C  = reshape(c, D+1, CV.nx).';
g  = C*CV.Tg;   gs = C*CV.Tdg;   th = g(2,:);
W11 = CV.Wc{1,1}(th) + 0*th;    W12 = CV.Wc{1,2}(th) + 0*th;    W22 = CV.Wc{2,2}(th) + 0*th;
detW = W11.*W22 - W12.^2;
q1 = ( W22.*gs(1,:) - W12.*gs(2,:))./detW;
q2 = (-W12.*gs(1,:) + W11.*gs(2,:))./detW;
E  = sum(CV.w_g .* (gs(1,:).*q1 + gs(2,:).*q2));
if nargout > 1
    dW11 = CV.dWc{1,1}(th) + 0*th;  dW12 = CV.dWc{1,2}(th) + 0*th;  dW22 = CV.dWc{2,2}(th) + 0*th;
    qdWq = dW11.*q1.^2 + 2*dW12.*q1.*q2 + dW22.*q2.^2;
    G    = 2*([q1; q2] .* CV.w_g)*CV.Tdg.' + [zeros(1, D+1); -(qdWq .* CV.w_g)*CV.Tg.'];
    grad = reshape(G.', [], 1);
end
end
