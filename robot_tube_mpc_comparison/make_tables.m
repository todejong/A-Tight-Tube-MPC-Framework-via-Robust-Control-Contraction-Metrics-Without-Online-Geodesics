% Prints TABLE IV (robot results) with the rows, order and rounding of the paper.
% Columns T1, T2, T3, T4 (NMPC); a scheme without a results file (plot_data/results_*.mat) is shown as '-'.
clear; clc;
here = fileparts(mfilename('fullpath'));             % folder of this script
tags = {'T1_robot', 'T2_robot', 'T3_robot', 'NMPC_robot'};
R = cell(1, 4);  have = false(1, 4);
for i = 1:4
    f = fullfile(here, 'plot_data', ['results_' tags{i} '.mat']);
    if isfile(f), S = load(f);  R{i} = S.res;  have(i) = true; end
end
med = @(t) 1e3*median(t(2:end), 'omitnan');          % k = 0 excluded [ms]
mx  = @(t) 1e3*max(t(2:end));
val = @(i, fun) ternary(have(i), fun, NaN);          % NaN (printed '-') if the results file is missing

% tightening at the largest tube of the first plan: delta_max (T1), max_i delta_{i|0} (T2, T3)
s2 = val(2, @() max(R{2}.Dpred0)/R{2}.delta);        % T2 stores c_j delta_max: rescale to max_i delta_{i|0}

tube = [val(1, @() R{1}.delta),         val(2, @() max(R{2}.Dpred0)),      val(3, @() R{3}.delta),         NaN];
obs  = [val(1, @() 100*R{1}.obs_tight), val(2, @() 100*R{2}.obs_tight*s2), val(3, @() 100*R{3}.obs_tight), 0];
u12  = [val(1, @() R{1}.tight(3)),      val(2, @() R{2}.tight(3)*s2),      val(3, @() R{3}.tight(3)),      0];
u3   = [val(1, @() R{1}.tight(4)),      val(2, @() R{2}.tight(4)*s2),      val(3, @() R{3}.tight(4)),      0];
dist = arrayfun(@(i) val(i, @() 100*R{i}.d_obs), 1:4);
Jcl  = arrayfun(@(i) val(i, @() R{i}.J_cl), 1:4);
mpcM = arrayfun(@(i) val(i, @() med(R{i}.t_mpc)), 1:4);
mpcX = arrayfun(@(i) val(i, @() mx(R{i}.t_mpc)), 1:4);
fbM  = [arrayfun(@(i) val(i, @() med(R{i}.t_feedback)), 1:3), NaN];
fbX  = [arrayfun(@(i) val(i, @() mx(R{i}.t_feedback)), 1:3), NaN];

fprintf('TABLE IV                              T1        T2        T3        T4\n');
fprintf('Tightening c_j delta at the largest tube of the first plan\n');
prow('  tube size delta',             tube, '%.4f');
prow('  obstacles [cm]',              obs,  '%.2f');
prow('  inputs u1, u2 [%]',           u12,  '%.1f');
prow('  input u3 [%]',                u3,   '%.1f');
fprintf('Closed loop\n');
prow('  min. obstacle distance [cm]', dist, '%.1f');
prow('  cost J_cl',                   Jcl,  '%.2f');
fprintf('Time per step [ms]\n');
prow('  MPC problem, median',         mpcM, '%.1f');
prow('  MPC problem, max',            mpcX, '%.1f');
prow('  input u_k, median',           fbM,  '%.1f');
prow('  input u_k, max',              fbX,  '%.1f');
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