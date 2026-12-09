% Video of the homothetic tube MPC (T2) for the omnidirectional robot.
% Runs T2_homothetic_tube_example.m (the plan of every time step is needed) and then shows, at every step k:
%   1) the initialization line x_bar*_{1|k-1} -> x_k with the selected nominal initial state x_bar*_{0|k} (35f)
%   2) the predicted nominal trajectory and the tube delta_{i|k}, propagated by (35d)
%   3) the applied input u_k moving the robot over one sampling period (exact flow of (49))
% Output: figures/T2_robot_video.mp4 (1080 x 1080, 30 fps). Run from this folder. The figure is drawn off screen.
T2_homothetic_tube_example;              % clears the workspace and runs T2 (Xpred, Xlog, Ulog, ... stay available)
close all;

%% Video settings
file   = fullfile('figures', 'T2_robot_video.mp4');
fps    = 30;
n_slow = 1;                              % the first n_slow steps are shown slowly (tube grows stage by stage)
f_init = [10 6];                         % frames per step [slow, fast]: initialization line
f_prop = [N+1 9];                        %                               prediction and tube propagation
f_hold = [10 3];                         %                               complete plan
f_move = [10 9];                         %                               motion over one sampling period
f_end  = fps;                            % still image at the end (1 s)
k_stop = find(vecnorm(Xlog(1:2,1:Tsim)) < 0.05, 1);        % stop shortly after reaching the target
if isempty(k_stop), k_stop = Tsim; end
k_stop = min(Tsim, k_stop + 5);

%% Tube of every plan: delta_{0|k} from (36) at k = 0 and from (35e) for k >= 1, then (35d)
Dk = cell(1, Tsim);
for k = 1:Tsim
    if k == 1
        d0 = sqrt(m_bar*norm(Xpred{1}(:,1) - Xlog(:,1))^2 + d_min^2);
    else
        xp = Xpred{k-1}(:,2);  dx = Xlog(:,k) - xp;  eta = 0;                    % line x_bar*_{1|k-1} -> x_k
        if dx'*dx > 0, eta = min(max((Xpred{k}(:,1) - xp)'*dx/(dx'*dx), 0), 1); end
        d0 = sqrt((1 - eta)*V2(Xlog(:,k), xp) + d_min^2);
    end
    d = zeros(1, N+1);  d(1) = d0;
    for i = 1:N, d(i+1) = grow(d(i)); end
    Dk{k} = d;
end

%% Robot drawn to scale
% The MPC treats the robot as a point: the constraints act on its center p. A robot of radius r_rob therefore
% satisfies them exactly when the physical obstacles are r_rob smaller (radius r_j - r_rob) and the walls are
% r_rob further out (|p_x|, |p_y| <= 2 + r_rob). The tube is drawn for the whole robot body: the projected
% tube of the center plus the robot radius (Minkowski sum).
r_rob = 0.06;                            % robot radius [m]
if any(obs_r <= r_rob), error('r_rob must be smaller than the obstacle radii'); end

%% Figure (colors of the paper figures)
c.true = [0.85 0.33 0.10];  c.nom = [0.30 0.55 0.85];  c.init = [0.20 0.60 0.30];
c.term = [0.20 0.60 0.30];  c.obs = [0.75 0.75 0.75];
c.circ = [cos(linspace(0, 2*pi, 100)); sin(linspace(0, 2*pi, 100))];
c.Wpp  = W_c(1:2,1:2);  c.r = r_rob;     % tube of the center projected on (p_x, p_y): {p_bar + delta sqrtm(Wpp) v, ||v|| <= 1}

fig = figure('Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 7.2 7.2], 'Visible', 'off', ...
             'PaperPositionMode', 'auto', 'InvertHardcopy', 'off');   % 7.2 in at 150 dpi = 1080 px
ax  = axes(fig, 'Position', [0.08 0.07 0.88 0.84]);  hold(ax, 'on');  box(ax, 'on');  grid(ax, 'on');
xl = [-2.2 0.8];  yl = [-2.2 0.7];
for j = 1:numel(obs_r)                                                       % physical obstacles
    e = obs_o(j,:)' + (obs_r(j) - r_rob)*c.circ;
    fill(ax, e(1,:), e(2,:), c.obs, 'EdgeColor', 'k');
end
wx = -x_max(1) - r_rob;  wy = -x_max(2) - r_rob;                             % physical walls
fill(ax, [xl(1) wx wx xl(1)], [yl(1) yl(1) yl(2) yl(2)], c.obs, 'EdgeColor', 'k');
fill(ax, [xl(1) xl(2) xl(2) xl(1)], [yl(1) yl(1) wy wy], c.obs, 'EdgeColor', 'k');
Pinv = inv(P_set);  e = sqrtm(Pinv(1:2,1:2))*c.circ;                         % terminal set of the center (x_ref = 0)
fill(ax, e(1,:), e(2,:), c.term, 'FaceAlpha', 0.25, 'EdgeColor', c.term);
daspect(ax, [1 1 1]);  xlim(ax, xl);  ylim(ax, yl);
set(ax, 'FontSize', 16, 'TickLabelInterpreter', 'latex', 'Layer', 'top');
xlabel(ax, '$p_x$ [m]', 'Interpreter', 'latex');  ylabel(ax, '$p_y$ [m]', 'Interpreter', 'latex');
lg = [plot(ax, NaN, NaN, 'o', 'MarkerSize', 9, 'MarkerFaceColor', c.true, 'MarkerEdgeColor', 'k'), ...
      plot(ax, NaN, NaN, '-', 'Color', c.true, 'LineWidth', 2), ...
      plot(ax, NaN, NaN, '-o', 'Color', c.nom, 'MarkerFaceColor', c.nom, 'MarkerSize', 4, 'LineWidth', 1.5), ...
      fill(ax, NaN, NaN, c.nom, 'FaceAlpha', 0.2, 'EdgeColor', c.nom), ...
      plot(ax, NaN, NaN, '--', 'Color', c.init, 'LineWidth', 2), ...
      fill(ax, NaN, NaN, c.obs, 'EdgeColor', 'k'), ...
      fill(ax, NaN, NaN, c.term, 'FaceAlpha', 0.25, 'EdgeColor', c.term)];
legend(ax, lg, {'robot', 'path of the robot', 'predicted nominal trajectory', 'tube (robot body)', ...
                'initialization line', 'obstacle / wall', 'terminal set'}, ...
       'Location', 'southeast', 'FontSize', 13, 'Interpreter', 'latex', 'AutoUpdate', 'off');
annotation(fig, 'textbox', [0.05 0.92 0.9 0.07], 'String', 'Homothetic tube MPC with robust control contraction metrics', ...
           'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'FontSize', 22, 'Interpreter', 'latex');

%% Frames
vw = VideoWriter(file, 'MPEG-4');  vw.FrameRate = fps;  vw.Quality = 95;  open(vw);
sz = [];  H = gobjects(0);  t_start = tic;
for k = 1:k_stop
    t_el = toc(t_start);
    fprintf('video: step %3d of %d (%3.0f%%), %5d frames, elapsed %4.0f s, remaining about %4.0f s\n', ...
            k, k_stop, 100*(k-1)/k_stop, vw.FrameCount, t_el, t_el/max(k-1, 1)*(k_stop - k + 1)*(k > 1));
    s  = 1 + (k > n_slow);                                % 1: slow, 2: fast
    xk = Xlog(:,k);  Xp = Xpred{k}(1:2,:);  D = Dk{k};  tr = Xlog(1:2,1:k);
    L  = [];
    if k > 1                                              % 1) initialization line
        L = [Xpred{k-1}(1:2,2), xk(1:2)];
        for f = 1:f_init(s)
            H = render(ax, H, c, tr, xk, [], [], L, Xp(:,1), false);  sz = write_frame(vw, fig, sz);
        end
    end
    for f = 1:f_prop(s) + f_hold(s)                       % 2) prediction and tube propagation
        j = min(N+1, ceil(f/f_prop(s)*(N+1)));
        H = render(ax, H, c, tr, xk, Xp(:,1:j), D(1:j), L, Xp(:,1), false);  sz = write_frame(vw, fig, sz);
    end
    for f = 1:f_move(s)                                   % 3) apply u_k
        x = f_exact(xk, Ulog(:,k), f/f_move(s)*Ts);
        H = render(ax, H, c, [tr, x(1:2)], x, Xp, D, [], [], true);  sz = write_frame(vw, fig, sz);
    end
end
H = render(ax, H, c, Xlog(1:2,1:k_stop+1), Xlog(:,k_stop+1), [], [], [], [], false);
for f = 1:f_end, sz = write_frame(vw, fig, sz); end
close(vw);
fprintf('video saved to %s (%.0f s of video, made in %.0f s)\n', file, vw.FrameCount/fps, toc(t_start));

%% Local functions
function H = render(ax, H, c, tr, x, Xp, D, L, x0bar, faded)
% redraws the moving parts: tubes, nominal prediction, initialization line, path and robot
delete(H(isgraphics(H)));  H = gobjects(0);
a = 0.18 - 0.1*faded;
n = c.circ;  Wn = c.Wpp*n;  Wn = Wn./sqrt(sum(n.*Wn, 1));                  % support points of the projected tube
for i = 1:size(Xp, 2)
    e = Xp(:,i) + D(i)*Wn + c.r*n;                                          % tube of the center + robot radius
    H(end+1) = fill(ax, e(1,:), e(2,:), c.nom, 'FaceAlpha', a, 'EdgeColor', c.nom, 'EdgeAlpha', 2*a); %#ok<AGROW>
end
if ~isempty(Xp)
    H(end+1) = plot(ax, Xp(1,:), Xp(2,:), '-o', 'Color', c.nom, 'MarkerFaceColor', c.nom, 'MarkerSize', 4, 'LineWidth', 1.5);
end
if ~isempty(L),     H(end+1) = plot(ax, L(1,:), L(2,:), '--', 'Color', c.init, 'LineWidth', 2); end
if ~isempty(x0bar), H(end+1) = plot(ax, x0bar(1), x0bar(2), 'o', 'MarkerSize', 7, 'MarkerFaceColor', c.nom, 'MarkerEdgeColor', 'k'); end
H(end+1) = plot(ax, tr(1,:), tr(2,:), '-', 'Color', c.true, 'LineWidth', 2);
H = [H, draw_robot(ax, x, c)];
end

function h = draw_robot(ax, x, c)
% omnidirectional robot of radius c.r at x = [p_x; p_y; theta]: round body, three omni wheels at 120 deg
% and a heading arrow, all rotating with theta
p = x(1:2);  th = x(3);  r = c.r;
R = @(a) [cos(a) -sin(a); sin(a) cos(a)];
body = p + r*c.circ;
h = fill(ax, body(1,:), body(2,:), c.true, 'EdgeColor', 'k', 'LineWidth', 1);
for a = th + [pi/3, pi, -pi/3]                                              % wheels on the rim, tangential
    w = p + R(a)*[0.92*r*ones(1,4); 0.45*r*[-1 1 1 -1]] + R(a)*[0.12*r*[-1 -1 1 1]; zeros(1,4)];
    h(end+1) = fill(ax, w(1,:), w(2,:), [0.15 0.15 0.15], 'EdgeColor', 'none'); %#ok<AGROW>
end
arrow = p + R(th)*[0.75*r 0.1*r 0.1*r; 0 0.35*r -0.35*r];                   % heading
h(end+1) = fill(ax, arrow(1,:), arrow(2,:), 'w', 'EdgeColor', 'k');
end

function sz = write_frame(vw, fig, sz)
% writes the current figure (rendered off screen, so independent of the screen size); all frames are
% cropped to the (even) size of the first one
img = print(fig, '-RGBImage', '-r150');
if isempty(sz), sz = 2*floor([size(img,1), size(img,2)]/2); end
writeVideo(vw, img(1:sz(1), 1:sz(2), :));
end