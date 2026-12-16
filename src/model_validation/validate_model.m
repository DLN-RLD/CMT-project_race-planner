clear; clc; close all;

% 1. Go to the project folder (two folders above this file)
cd(fileparts(mfilename('fullpath')));   % we are now in: CMT-project_race-planner/src/model_validation
cd ..                                   % we are now in: CMT-project_race-planner/src
cd ..                                   % we are now in: CMT-project_race-planner (the project folder)
addpath('src', 'bin');
data_folder = 'data/validation';        % contains races.csv and gpx_files

% 2. Parameters
alpha = 0.05;            % significance level of the Student test (5 %)
endurance_index = -5.4;  % Peronnet-Thibault index: -5 = very good endurance, -10 = low endurance
Rin_h = 90;              % carbohydrate intake [g/h], the same for everyone (Jeukendrup: 60 to 90 g/h)
Rmax_h = 90;             % maximal carbohydrate oxidation [g/h], as in run_model.m
v_downhill_max = 0;      % 0 = no speed limit downhill, as in run_model.m
loading_level = 1;       % 1 = maximal glycogen stores, as in run_model.m

% Initial glycogen G0: same formula and same constants as compute_G0 in run_model.m (Rapoport, 2010)
m_liver = 0.025;         % the liver represents 2.5 % of the body mass
m_legs = 0.205;          % the leg muscles represent 20.5 % of the body mass
rho_c = 4.0;             % energy contained in 1 g of carbohydrate [kcal/g]
rho_l = 195.0 + loading_level * (360.0 - 195.0);   % energy stored in 1 kg of liver [kcal/kg]
rho_m = 80.0 + loading_level * (144.0 - 80.0);     % energy stored in 1 kg of leg muscle [kcal/kg]

% Compile the C solver if the compiled file does not exist yet
mex_file = ['bin/mex_solver.' mexext];
if exist(mex_file, 'file') == 0
    mex -R2018a src/codeC/mex_solver.c src/codeC/model.c -Isrc/codeC -outdir bin
end

% 3. Read the table of runners
T = readtable([data_folder '/races.csv']);
n = height(T);           % number of runners
t_real = T.t_real_s;     % real times [s]

% 4. Loop over all runners: time prediction
t_pred = zeros(n, 1);    % predicted times [s]
limiting = strings(n, 1);  % limit that decides: "aerobic" or "glycogen"

for i = 1:n
    % GPX file of the race of this runner
    gpxFile = [data_folder '/gpx_files/' T.race_id{i} '.gpx'];
    gpx2table;                          % creates clean_table
    slopes = clean_table.slopes;
    distances = clean_table.distances;

    % Runner (same fields as in run_model.m)
    runner.mass = T.weight_kg(i);
    runner.vma = T.vma_kmh(i);
    runner.G0 = runner.mass * (m_liver*rho_l + m_legs*rho_m) / rho_c;
    runner.endurance_index = endurance_index;
    runner.Rin_h = Rin_h;
    runner.Rmax_h = Rmax_h;
    runner.v_downhill_max = v_downhill_max;

    % Run the model. Outputs: intensity, total time [s], final glycogen, profile of the race
    [I_opt, t_tot, G_final, prof] = mex_solver(distances, slopes, runner);
    t_pred(i) = t_tot;
    limiting(i) = string(prof.limiting_factor);
end

% 5. Error of each runner, in %
% error > 0: the model is too slow, error < 0: the model is too fast
err = zeros(n, 1);
for i = 1:n
    err(i) = 100 * (t_pred(i) - t_real(i)) / t_real(i);
end

% Table of results (times are in minutes)
Results = table(T.runner, T.group, round(t_real/60, 1), round(t_pred/60, 1), round(err, 1), limiting, ...
    'VariableNames', {'Runner', 'Group', 'Real_min', 'Predicted_min', 'Error_pct', 'Limiting_factor'});
disp('Results for each runner:')
disp(Results)

% 6. Statistics for each group, then for all runners
groups = unique(T.group, 'stable');     % list of the different group names, in the order of the file
nG = length(groups);                    % number of groups
group_names = [groups; {'All'}];        % the last row is for all runners

n_group = zeros(nG+1, 1);               % number of runners
mean_err = zeros(nG+1, 1);              % mean error
mean_abs_err = zeros(nG+1, 1);          % mean absolute error
t_stat = zeros(nG+1, 1);                % observed Student statistic
t_c = zeros(nG+1, 1);                   % critical Student value
p_val = zeros(nG+1, 1);                 % p-value
ci = zeros(nG+1, 1);                    % half-width of the 95 % confidence interval
conclusion = cell(nG+1, 1);             % text of the conclusion

for g = 1:nG+1
    % e = errors of the runners of this group
    if g == nG+1
        e = err;                        % last row: all runners
    else
        e = [];
        for i = 1:n
            if strcmp(T.group{i}, groups{g}) == 1
                e = [e; err(i)];        % adds the error of runner i to the list
            end
        end
    end

    % Student test on the mean (unknown variance), as in the course.
    % H0: mu = mu0 with mu0 = 0 (the mean error of the model is zero)
    m = length(e);                          % number of runners of the group
    mean_e = mean(e);                       % empirical mean
    S = std(e);                             % empirical standard deviation (division by m-1)
    t_obs = mean_e / (S / sqrt(m));         % observed T = (mean - mu0) / (S / sqrt(n))
    t_crit = tinv(1 - alpha/2, m - 1);      % quantile t_{n-1, 1-alpha/2} of the Student distribution
    p_obs = 2 * (1 - tcdf(abs(t_obs), m - 1));   % two-sided p-value: Pr(|T| >= |t_obs|)
    half_ci = t_crit * S / sqrt(m);         % confidence interval: mean +- t_crit * S / sqrt(n)

    n_group(g) = m;
    mean_err(g) = mean_e;
    mean_abs_err(g) = mean(abs(e));
    t_stat(g) = t_obs;
    t_c(g) = t_crit;
    p_val(g) = p_obs;
    ci(g) = half_ci;
    % Approach 1: H0 is rejected if |t_obs| > t_crit (approach 2, p_obs < alpha, gives the same answer)
    if abs(t_obs) > t_crit
        conclusion{g} = 'significant bias';
    else
        conclusion{g} = 'no bias detected';
    end
end

Stats = table(group_names, n_group, round(mean_err, 2), round(mean_abs_err, 2), round(t_stat, 2), round(t_c, 2), round(p_val, 3), conclusion, ...
    'VariableNames', {'Group', 'n', 'Mean_error', 'Mean_abs_error', 't_obs', 't_crit', 'p', 'Conclusion'});
disp('Errors for each group (in %), Student test with H0: mean error = 0')
disp(Stats)

if exist('results/validation', 'dir') == 0
    mkdir('results/validation');
end
writetable(Results, 'results/validation/results_per_runner.csv');
writetable(Stats, 'results/validation/stats_per_group.csv');

% 7. Plots
if exist('results/validation', 'dir') == 0
    mkdir('results/validation');
end

% Figure 1: error of each runner
f1 = figure;
bar(err);
hold on;
plot([0 n+1], [0 0], 'k-');
set(gca, 'XTick', 1:n, 'XTickLabel', T.runner, 'XTickLabelRotation', 60);
ylabel('Error on the time [%] (> 0: model too slow)');
title('Error for each runner');
grid on;
saveas(f1, 'results/validation/error_per_runner.png');

% Figure 2: mean error and mean absolute error of each group
f2 = figure;
x = 1:nG+1;
bar(x - 0.15, mean_err, 0.3);
hold on;
bar(x + 0.15, mean_abs_err, 0.3);
errorbar(x - 0.15, mean_err, ci, 'k.');      % error bars = 95 % confidence interval
plot([0 nG+2], [0 0], 'k-');
set(gca, 'XTick', x, 'XTickLabel', group_names);
ylabel('Error [%]');
legend('Mean error (with 95 % interval)', 'Mean absolute error');
title('Error for each group');
grid on;
saveas(f2, 'results/validation/error_per_group.png');
