function [C, E] = energy_rule(C_cand, a, b, CV)
% RCCM, initialization rule (43) / feedback rule (44): the candidate curve or the line a -> b, whichever
% has the smaller energy on the Hermite grid.
C_ln = curve_line(a, b, CV);
E_c  = curve_energy(C_cand, CV.Tm, CV.Tdm, CV.w, CV);
E_l  = curve_energy(C_ln,   CV.Tm, CV.Tdm, CV.w, CV);
if E_c <= E_l, C = C_cand; E = E_c; else, C = C_ln; E = E_l; end
end
