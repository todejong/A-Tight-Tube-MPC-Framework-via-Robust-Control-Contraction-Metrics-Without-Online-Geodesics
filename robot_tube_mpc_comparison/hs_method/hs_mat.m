function Mx = hs_mat(C, EX, x)
% symmetric 3x3 polynomial matrix of Higuchi-Sato (Tables III/IV) at x = [x; y; theta]
v = (C.' * prod(x(:).'.^EX, 2)).';                   % (11 12 13 22 23 33)
Mx = [v(1) v(2) v(3); v(2) v(4) v(5); v(3) v(5) v(6)];
end
