% Prints TABLE III (pendulum results) with the rows, order and rounding of the paper.
% Columns T1, T2, T3, T4 (NMPC); a scheme without a results file (plot_data/results_*.mat) is shown as '-'.
clear; clc;
here = fileparts(mfilename('fullpath'));             % folder of this script
tags = {'T1_const', 'T2_homothetic', 'T3_sasfi', 'NMPC'};
R = cell(1, 4);  have = false(1, 4);
for i = 1:4
    f = fullfile(here, 'plot_data', ['results_' tags{i} '.mat']);
    if isfile(f), S = load(f);  R{i} = S.res;  have(i) = true; end
end
P   = load(fullfile(here, 'learned_rccm', 'rccm.mat'), 'th_max', 'om_max', 'u_max');   % constraint bounds
med = @(t) 1e3*median(t(2:end), 'omitnan');          % k = 0 excluded [ms]
mx  = @(t) 1e3*max(t(2:end));
val = @(i, fun) ternary(have(i), fun, NaN);          % NaN (printed '-') if the results file is missing

% maximum tightening along the closed loop: delta_max (T1), max_k delta*_{0|k} (T2, T3)
dl   = @(r) ternary(isfield(r, 'delta_lim'), @() r.delta_lim, r.delta);
tube = [arrayfun(@(i) val(i, @() dl(R{i})), 1:3), NaN];
tw   = [arrayfun(@(i) val(i, @() R{i}.tight(1)), 1:3), 0];
tt   = [arrayfun(@(i) val(i, @() R{i}.tight(2)), 1:3), 0];
tu   = [arrayfun(@(i) val(i, @() R{i}.tight(3)), 1:3), 0];

% closed loop: constraints satisfied by the true state x = [omega; theta] and the applied input
sat  = @(r) max(abs(r.Xlog(1,:))) <= P.om_max && max(abs(r.Xlog(2,:))) <= P.th_max && max(abs(r.Ulog(:))) <= P.u_max;
ok   = arrayfun(@(i) val(i, @() double(sat(R{i}))), 1:4);
Jcl  = arrayfun(@(i) val(i, @() R{i}.J_cl), 1:4);

% quadrature and interpolation errors (48), T1 and T2 only
errf = @(r, fld) ternary(isfield(r, fld), @() max(r.(fld)), NaN);   % NaN if not saved
eI   = [arrayfun(@(i) val(i, @() errf(R{i}, 'err_init')), 1:2), NaN, NaN];   % initialization curve
eE   = [arrayfun(@(i) val(i, @() errf(R{i}, 'err_fb')),   1:2), NaN, NaN];   % feedback curve
eip  = [arrayfun(@(i) val(i, @() errf(R{i}, 'err_ip')), 1:2), NaN, NaN];
eu   = [arrayfun(@(i) val(i, @() errf(R{i}, 'err_u')),  1:2), NaN, NaN];

% time per step [ms]
mpcM = arrayfun(@(i) val(i, @() med(R{i}.t_mpc)), 1:4);
mpcX = arrayfun(@(i) val(i, @() mx(R{i}.t_mpc)),  1:4);
fbM  = [arrayfun(@(i) val(i, @() med(R{i}.t_feedback)), 1:3), NaN];
fbX  = [arrayfun(@(i) val(i, @() mx(R{i}.t_feedback)),  1:3), NaN];
totM = arrayfun(@(i) val(i, @() med(R{i}.t_mpc + R{i}.t_feedback)), 1:4);
totX = arrayfun(@(i) val(i, @() mx(R{i}.t_mpc + R{i}.t_feedback)),  1:4);

fprintf('TABLE III                             T1        T2        T3        T4\n');
fprintf('Maximum tightening along the closed loop\n');
prow('  tube size delta',            tube, '%.4f');
prow('  state omega [%]',            tw,   '%.1f');
prow('  state theta [%]',            tt,   '%.1f');
prow('  input u [%]',                tu,   '%.1f');
fprintf('Closed loop\n');
yn = {'no', 'yes'};  c = repmat({'-'}, 1, 4);  c(have) = yn(ok(have) + 1);
fprintf('%-30s %9s %9s %9s %9s\n', '  constraints satisfied', c{:});
prow('  cost J_cl',                  Jcl,  '%.2f');
fprintf('Quadrature and interpolation error, N_w = 20\n');
prow('  init. curve e_init',         eI,   '%.0e');
prow('  feedback curve e_E',         eE,   '%.0e');
prow('  interpolation e_ip',         eip,  '%.0e');
prow('  input e_u',                  eu,   '%.0e');
fprintf('Time per step [ms]\n');
prow('  MPC problem, median',        mpcM, '%.2f');
prow('  MPC problem, max',           mpcX, '%.2f');
prow('  curves / geodesic, median',  fbM,  '%.2f');
prow('  curves / geodesic, max',     fbX,  '%.2f');
prow('  total, median',              totM, '%.2f');
prow('  total, max',                 totX, '%.2f');
if have(4), fprintf('\nT4 (NMPC) infeasible in %d of %d steps\n', sum(R{4}.infeas), numel(R{4}.infeas)); end

%% Local functions
function prow(name, v, fmt)
% one row: label, then the four columns; NaN -> '-', exact 0 -> '0'
c = cell(1, 4);
for i = 1:4
    if isnan(v(i)),   c{i} = '-';
    elseif v(i) == 0, c{i} = '0';
    else,             c{i} = sprintf(fmt, v(i));
    end
end
fprintf('%-30s %9s %9s %9s %9s\n', name, c{:});
end

function out = ternary(c, f, alt)
if c, out = f(); else, out = alt; end
end