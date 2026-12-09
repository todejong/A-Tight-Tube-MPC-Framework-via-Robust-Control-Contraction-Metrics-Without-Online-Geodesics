function [CV, W_fcn, dW_dxi_fcn] = setup_curves(N_w, W_fun, Y_fun, K_fun, A_num, f_hat, p_fun, dp_fun, th_dom)
% Curves, quadrature grids, metric and model data, the SAME for all schemes.
%
% All curves (RCCM feedback curve, Higuchi-Sato MPC curve and geodesic) are gamma(s) = C T(s) with the
% Chebyshev polynomials T_0..T_{N_gamma}(2s-1), N_gamma = 2 N_w + 1. Each scheme uses the grids its
% algorithm needs:
%   Hermite grid   s_q, w   (N_w + 1 nodes)   RCCM: energy rules and Hermite interpolation, exact for
%                                              N_gamma = 2 N_w + 1 (values + derivatives at N_w + 1 nodes)
%   input grid     r_u, w_u (2 N_w + 1 nodes) BOTH: input integral u_k = u_bar + int K(gamma) gamma',
%                                              exact for constant K (integrand degree N_gamma - 1)
%   geodesic grid  s_g, w_g (2 N_gamma + 1)   Higuchi-Sato: MINIMIZED energy (geodesic, MPC curve),
%                                              exact for constant M (integrand degree 2 N_gamma - 2)
%   reference grid           (>= 4 N_gamma)   accuracy measurement only (not timed)
% Outputs W_fcn, dW_dxi_fcn are in the format of Zhao et al. (only used for checks against their code).

nx = 2;
N_gamma = 2*N_w + 1;
CV.nx = nx;  CV.N_gamma = N_gamma;

% Hermite grid (RCCM)
[CV.s, CV.w]     = clencurt(N_w);                   % Zhao et al.: nodes on [0,1], s_1 = 0, s_end = 1
CV.Nq            = numel(CV.s);
[CV.Tm, CV.Tdm]  = cheb_basis(CV.s, N_gamma);
CV.T_bar_inv     = inv([CV.Tm, CV.Tdm]);            % square since N_gamma + 1 = 2 (N_w + 1)

% input grid (both): r_u for u_k, and r_i * s_q (q < end) for the input curve at the Hermite nodes
[CV.r_u, CV.w_u] = clencurt(2*N_w);
CV.Nr            = numel(CV.r_u);
[CV.T_u, CV.Td_u] = cheb_basis(CV.r_u, N_gamma);
ss               = reshape(CV.r_u(:)*CV.s(1:end-1), 1, []);     % column (q-1)*Nr + i = r_i s_q
[CV.T_ss, CV.Td_ss] = cheb_basis(ss, N_gamma);

% geodesic grid (Higuchi-Sato)
CV.Ng            = 2*N_gamma;
[CV.s_g, CV.w_g] = clencurt(CV.Ng);
[CV.Tg, CV.Tdg]  = cheb_basis(CV.s_g, N_gamma);

% reference grid (accuracy only)
N_ref              = max(128, 4*N_gamma);
[s_ref, CV.w_ref]  = clencurt(N_ref);
[CV.T_ref, CV.Td_ref] = cheb_basis(s_ref, N_gamma);

% metric W(theta), its derivative and K(theta) = Y W^{-1} as fast vectorized functions
syms x2 real
Wsym = W_fun(x2);   dWsym = diff(Wsym, x2);   Ysym = Y_fun(x2);
CV.Wc = cell(2,2);  CV.dWc = cell(2,2);  CV.Yc = cell(1,2);
for a = 1:2
    for b = 1:2
        CV.Wc{a,b}  = matlabFunction(Wsym(a,b),  'Vars', x2);
        CV.dWc{a,b} = matlabFunction(dWsym(a,b), 'Vars', x2);
    end
    CV.Yc{a} = matlabFunction(Ysym(1,a), 'Vars', x2);
end
W_th  = matlabFunction(Wsym,  'Vars', x2);
dW_th = matlabFunction(dWsym, 'Vars', x2);
Y_th  = matlabFunction(Ysym,  'Vars', x2);
W_fcn      = @(x) W_th(x(2));                       % format of Zhao et al.
dW_dxi_fcn = @(i, x) (i == 2)*dW_th(x(2));
Y_fcn      = @(x) Y_th(x(2));

% nominal model f_hat(x, u) = [a om - c p(th) + d u; th + Ts om]
A0 = A_num(1);   B_hat = f_hat([0;0], 1) - f_hat([0;0], 0);
CV.a = A0(1,1);  CV.Ts = A0(2,1);  CV.d = B_hat(1);  CV.c = -A0(1,2)/dp_fun(1);
CV.p_fun = p_fun;  CV.dp_fun = dp_fun;

%% checks of the vectorized functions against the original ones
th_t = 0.3*th_dom;
if norm(K_from_WY(th_t, CV.Wc, CV.Yc)' - K_fun(th_t)) > 1e-6*max(1, norm(K_fun(th_t)))
    error('K_from_WY does not match K_fun');
end
G_t = [linspace(-3, 3, 5); linspace(-4, 4, 5)];  u_t = linspace(-5, 5, 5);
if norm(model_vec(G_t, u_t, CV) - cell2mat(arrayfun(@(q) f_hat(G_t(:,q), u_t(q)), 1:5, 'UniformOutput', false))) > 1e-10
    error('model_vec does not match f_hat');
end
C_t = curve_line([0.5; -1], [1.2; 0.4], CV);
C_t(:,3) = [0.1; -0.2];                             % a curved test curve
E_t = curve_energy(C_t, CV.Tm, CV.Tdm, CV.w, CV);
if abs(E_t - RiemannEnergy(reshape(C_t.', [], 1), nx, N_gamma, N_w, CV.Tm, CV.Tdm, CV.w, W_fcn)) > 1e-10*E_t
    error('curve_energy does not match RiemannEnergy');
end
g_t = C_t*CV.T_u;  gs_t = C_t*CV.Td_u;  u_loop = 0.3;            % loop of ccm_law.m (Zhao et al.)
for q = 1:CV.Nr, u_loop = u_loop + CV.w_u(q)*(Y_fcn(g_t(:,q))*(W_fcn(g_t(:,q))\gs_t(:,q))); end
u_t = feedback_input(C_t, 0.3, CV);
if abs(u_loop - u_t) > 1e-8*max(1, abs(u_loop)), error('feedback_input does not match ccm_law'); end
end
