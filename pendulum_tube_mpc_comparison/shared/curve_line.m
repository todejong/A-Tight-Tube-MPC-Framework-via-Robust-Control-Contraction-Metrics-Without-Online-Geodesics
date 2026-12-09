function C = curve_line(a, b, CV)
% coefficients of the straight line a -> b, gamma(s) = C T(s)
C = [(a+b)/2, (b-a)/2, zeros(CV.nx, CV.N_gamma-1)];
end
