function [u, E, C] = geodesic_feedback(x_nom, u_nom, x, geo, CV)
% T3, feedback (14) as in ccm_law.m of Zhao et al.: minimizing geodesic x_nom -> x by fmincon from
% the straight line, then u = u_nom + int_0^1 K(gamma) gamma' ds with feedback_input (SAME function as RCCM).
% C: coefficients of the geodesic, gamma(s) = C T(s).  E: its energy on the geodesic grid.
n = geo.n;  D = geo.D;
C0 = [(x_nom + x)/2, (x - x_nom)/2, zeros(n, D-1)];        % straight line, same as curve_line
prob = geo.nlprob;  prob.beq = [x_nom; x];  prob.x0 = reshape(C0.', [], 1);
[copt, E, exitflag] = fmincon(prob);
if exitflag < 0, disp('geodesic optimization problem failed!'); end
C = reshape(copt, D+1, n).';
u = feedback_input(C, u_nom, CV);
end
