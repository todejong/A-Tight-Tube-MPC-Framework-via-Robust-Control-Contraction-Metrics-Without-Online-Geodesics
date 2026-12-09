function [Z, V] = waypoint_guess(x0, WP, N, Ts, f_hat, u_max)
% Initial guess for the MPC at k = 0 (the SAME for all schemes): follow the polygon x0 -> waypoints -> 0
% at constant speed in N steps, simulated with the nominal model f_hat (dynamically consistent).
% Body-frame velocities u = R(theta)' v_world, heading driven to 0, inputs clipped to the bounds.
% WP = [] gives the straight line x0 -> 0.
P  = [x0(1:2)'; WP; 0 0];
sg = vecnorm(diff(P), 2, 2);  cs = [0; cumsum(sg)];
Z = zeros(3, N+1);  V = zeros(3, N);  Z(:,1) = x0;
for i = 1:N
    s  = min(i/N, 1)*cs(end);  j = min(find(cs <= s, 1, 'last'), numel(sg));
    pd = P(j,:)' + (P(j+1,:) - P(j,:))'*(s - cs(j))/sg(j);           % desired position at step i
    th = Z(3,i);  Rt = [cos(th) sin(th); -sin(th) cos(th)];          % R(theta)'
    u  = [Rt*(pd - Z(1:2,i))/Ts; -th/max((N - i + 1)*Ts, Ts)];
    V(:,i)   = min(max(u, -u_max), u_max);
    Z(:,i+1) = f_hat(Z(:,i), V(:,i));
end
end
