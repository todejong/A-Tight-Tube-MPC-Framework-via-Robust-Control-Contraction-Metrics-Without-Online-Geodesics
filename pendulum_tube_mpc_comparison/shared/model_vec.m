function F = model_vec(G, Gu, CV)
% nominal model f_hat(x, u), vectorized over the columns of G (states) and Gu (inputs)
F = [CV.a*G(1,:) - CV.c*CV.p_fun(G(2,:)).' + CV.d*Gu;  G(2,:) + CV.Ts*G(1,:)];
end
