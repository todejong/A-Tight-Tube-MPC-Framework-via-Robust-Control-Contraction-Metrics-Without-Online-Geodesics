function [T, Td] = cheb_basis(s, n)
% Chebyshev polynomials T_0..T_n in the variable 2s-1, s in [0,1], at the points s (row), and d/ds.
% Same basis for ALL curves of ALL schemes. Uses compute_cheby of Zhao et al. (dT/ds = 2 dT/dt).
[T, Td] = compute_cheby(numel(s)-1, n, 2*s - 1);
Td = 2*Td;
end
