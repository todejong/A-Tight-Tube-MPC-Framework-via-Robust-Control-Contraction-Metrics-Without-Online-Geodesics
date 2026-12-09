function T = cheb_T_cas(s, n)
% RCCM MPC, symbolic (CasADi) Chebyshev polynomials T_0..T_n(2s-1) via the three-term recurrence
% (same values as cheb_basis, smooth at s = 0 and s = 1, so safe for IPOPT derivatives)
t = 2*s - 1;
T = casadi.SX.zeros(n+1, 1);
T(1) = 1;
if n >= 1, T(2) = t; end
for j = 3:n+1
    T(j) = 2*t*T(j-1) - T(j-2);
end
end
