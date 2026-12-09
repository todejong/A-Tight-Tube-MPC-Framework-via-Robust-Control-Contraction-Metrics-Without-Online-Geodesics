function fig = plot_robot_xy(res, view, k_end)
% (x, y) figure of one scheme, colors of the pendulum figures, no legend (single legend in LaTeX).
% view = 'plan'  : plan of the first MPC solve with its predicted tubes delta_{i|0} (as in Fig. 3 of [HS])
% res fields: Xlog, Xbarlog, Xpred0, Dpred0, W_pp (2x2 or 2x2xT), obs_o, obs_r, obs_tight (radius
% increase [m] of the tightened obstacles, 0 = none), P_set ([] = terminal point), x_max,
% optional infeas (1 x T logical): steps where the NMPC was infeasible (open loop), red crosses at x_k
if nargin < 2, view = 'plan'; end
T = size(res.Xbarlog, 2);
if nargin < 3, k_end = min(60, T); end
cTrue = [0.85 0.33 0.10];  cNom = [0.30 0.55 0.85];  cTig = [0.95 0.55 0.10];  cTerm = [0.20 0.60 0.30];
cObs  = [0.85 0.85 0.85];
circ  = [cos(linspace(0, 2*pi, 100)); sin(linspace(0, 2*pi, 100))];
W_pp  = res.W_pp;
switch view
    case 'plan',   Xn = res.Xpred0;  Dn = res.Dpred0;  Wn = repmat(W_pp(:,:,1), 1, 1, size(Xn,2));  it = 1:size(Xn,2);
end

fig = figure('Units', 'centimeters', 'Position', [2 2 4.25 4.25]);  hold on;  box on;  grid on
for j = 1:numel(res.obs_r)
    c = res.obs_o(j,:)' + res.obs_r(j)*circ;
    fill(c(1,:), c(2,:), cObs, 'EdgeColor', 'r', 'LineStyle', '--');                 % constraint
    if res.obs_tight > 0
        c = res.obs_o(j,:)' + (res.obs_r(j) + res.obs_tight)*circ;
        plot(c(1,:), c(2,:), ':', 'Color', cTig, 'LineWidth', 1);                    % tightened constraint
    end
end
if ~isempty(res.P_set)                                                               % terminal set
    Pinv = inv(res.P_set);  e = sqrtm(Pinv(1:2,1:2))*circ;
    fill(e(1,:), e(2,:), cTerm, 'FaceAlpha', 0.25, 'EdgeColor', cTerm);
else                                                                                 % terminal point
    plot(0, 0, 'o', 'Color', cTerm, 'LineWidth', 1, 'MarkerSize', 5);
end
for i = it(Dn(it) > 0)                                                               % tubes (none for NMPC)
    e = Xn(1:2,i) + Dn(i)*sqrtm(Wn(:,:,i))*circ;
    fill(e(1,:), e(2,:), cNom, 'FaceAlpha', 0.15, 'EdgeColor', cNom);
end
plot(Xn(1,:), Xn(2,:), '-', 'Color', cNom);                                           % nominal
plot(res.Xlog(1,1:k_end+1), res.Xlog(2,1:k_end+1), '-', 'Color', cTrue);             % true
plot(res.Xlog(1,1), res.Xlog(2,1), 'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 4);    % x_0
if isfield(res, 'infeas') && any(res.infeas)                                          % NMPC infeasible
    ki = find(res.infeas);
    plot(res.Xlog(1,ki), res.Xlog(2,ki), 'rx', 'MarkerSize', 5, 'LineWidth', 1);
end
xline(-res.x_max(1), 'r--');  yline(-res.x_max(2), 'r--');                           % state box (visible part)
daspect([1 1 1]);  xlim([-2.08 0.78]);  ylim([-2.08 0.58]);
set(gca, 'FontName', 'Times New Roman', 'FontSize', 8, 'XTick', -2:0.5:0.5, 'YTick', -2:0.5:0.5, ...
    'XTickLabel', {'-2', '', '-1', '', '0', ''}, 'YTickLabel', {'-2', '', '-1', '', '0', ''})
xlabel('x [m]');  ylabel('y [m]')
end
