test_mex; % imports the variables from test_mex.m

close all;

addpath("bin");
if ~isfile(fullfile("bin", "mex_solver." + mexext))
    mex -R2018a src/codeC/mex_solver.c src/codeC/model.c -Isrc/codeC -outdir bin
end

% ---------- Setup our "base" runner ----------
base_runner = runner;
base_runner.Rin_h = 0

%%%%%%%%%%%% FIGURE 1 %%%%%%%%%%%%%

% ---------- Glycogen intake strategy vs total time ----------
Rin_list = [0 30 60 90 120];
t_Rin = zeros(size(Rin_list));
for k = 1:numel(Rin_list)
    current_runner = base_runner;
    current_runner.Rin_h = Rin_list(k);
    [~, t_Rin(k), ~, ~] = mex_solver(distances, slopes, current_runner);
end

% ---------- Body mass vs total time ----------
mass_list = [55 60 65 70 75 80 85 90 95 100];
t_mass = zeros(size(mass_list));
for k = 1:numel(mass_list)
    current_runner = base_runner;  current_runner.mass = mass_list(k);
    [~, t_mass(k), ~, ~] = mex_solver(distances, slopes, current_runner);
end

% ---------- vma vs total time ----------
vma_list = [10 12 14 16 18 20 22 24];
t_vma = zeros(size(vma_list));
for k = 1:numel(vma_list)
    current_runner = base_runner;
    current_runner.vma = vma_list(k);
    [~, t_vma(k), ~, ~] = mex_solver(distances, slopes, current_runner);
end

% ---------- G0 vs total time ----------
G0_list = [200 300 400 500 600];
t_G0 = zeros(size(G0_list));
for k = 1:numel(G0_list)
    current_runner = base_runner;
    current_runner.G0 = G0_list(k);
    [~, t_G0(k), ~, ~] = mex_solver(distances, slopes, current_runner);
end

% ---------- Fatigue rate vs total time ----------
fat_list = [0 0.0005 0.001 0.0015 0.002 0.003];
t_fat = zeros(size(fat_list));
for k = 1:numel(fat_list)
    current_runner = base_runner;  current_runner.fatigue_rate = fat_list(k);
    [~, t_fat(k), ~, ~] = mex_solver(distances, slopes, current_runner);
end

% ---------- endurance_index vs total time ----------
end_list = [-12 -10 -7.5 -5 -3];
t_end = zeros(size(end_list));
for k = 1:numel(end_list)
    current_runner = base_runner;  current_runner.endurance_index = end_list(k);
    [~, t_end(k), ~, ~] = mex_solver(distances, slopes, current_runner);
end

% ---------- terrain_factor vs total time ----------
ter_list = [1.00 1.05 1.10 1.15 1.20];
t_ter = zeros(size(ter_list));
for k = 1:numel(ter_list)
    current_runner = base_runner;  current_runner.terrain_factor = ter_list(k);
    [~, t_ter(k), ~, ~] = mex_solver(distances, slopes, current_runner);
end

% ---------- height vs total time ----------
hgt_list = [1.60 1.65 1.70 1.75 1.80 1.85 1.90];
t_hgt = zeros(size(hgt_list));
for k = 1:numel(hgt_list)
    current_runner = base_runner;  current_runner.height = hgt_list(k);
    [~, t_hgt(k), ~, ~] = mex_solver(distances, slopes, current_runner);
end

% ---------- Plot figure 1 ----------
figure('WindowState', 'maximized');
tiledlayout(4, 2, 'TileSpacing', 'compact', 'Padding', 'compact');   % 2 columns = wide panels

nexttile; make_plot(Rin_list,  t_Rin/3600,  'Carbohydrate intake (g/h)', 'Total time (h)');
nexttile; make_plot(mass_list, t_mass/3600, 'Body mass (kg)',            'Total time (h)');
nexttile; make_plot(vma_list,  t_vma/3600,  'vma (km/h)',                'Total time (h)');
nexttile; make_plot(G0_list,   t_G0/3600,   'Initial glycogen G0 (g)',   'Total time (h)');
nexttile; make_plot(fat_list,  t_fat/3600,  'Fatigue rate',              'Total time (h)');
nexttile; make_plot(end_list,  t_end/3600,  'Endurance index',           'Total time (h)');
nexttile; make_plot(ter_list,  t_ter/3600,  'Terrain technicity factor', 'Total time (h)');
nexttile; make_plot(hgt_list,  t_hgt/3600,  'Height (m)',                'Total time (h)');


% -----------------------------------------------------------------------------
% -----------------------------------------------------------------------------


% ---------- Data for figure 2 ----------
[~, ~, ~, prof] = mex_solver(distances, slopes, base_runner);

x0        = [0; cumsum(distances)] / 1000;      % segment edges (km), n+1 values
if exist('altR', 'var')
    alt = altR;                                 % absolute altitude from the GPX (m), n+1 values
else
    alt = [0; cumsum(distances .* slopes)];     % relative altitude rebuilt from the slopes (m)
end
speed_kmh = prof.speed_ms * 3.6;                % per segment, n values
walk      = prof.is_walking(:)' > 0.5;          % row vector, true = walking
seg_time  = diff([0; prof.cum_time_s]);         % duration of each segment (s)
pace      = seg_time ./ (distances/1000) / 60;  % pace (min/km)

% Coordinates used to shade the walking segments
xs = reshape([x0(1:end-1)'; x0(2:end)'], [], 1);
ys = reshape([walk; walk], [], 1);              % 0 or 1, same length as xs

% Passage times (shown in the command window)
passage = table(prof.cum_dist_m/1000, duration(0, 0, round(prof.cum_time_s)), ...
    duration(0, 0, round(seg_time)), pace, ...
    'VariableNames', {'CumDist_km', 'CumTime', 'SegTime', 'Pace_min_km'});
disp(head(passage, 10));

% ---------- Figure 2: detailed profile of the reference course ----------
figure('WindowState', 'maximized');
tiledlayout(4, 2, 'TileSpacing', 'compact', 'Padding', 'compact');   % 2 columns = wide panels

% Altitude and speed
nexttile;
yyaxis left
plot(x0, alt, 'LineWidth', 1.5); ylabel('Altitude (m)');
yyaxis right
stairs(x0, [speed_kmh; speed_kmh(end)], 'LineWidth', 1.5); ylabel('Speed (km/h)');
xlabel('Distance (km)'); grid on

% Slope and speed
nexttile;
yyaxis left
stairs(x0, [slopes; slopes(end)] * 100, 'LineWidth', 1.5); ylabel('Slope (%)');
yyaxis right
stairs(x0, [speed_kmh; speed_kmh(end)], 'LineWidth', 1.5); ylabel('Speed (km/h)');
xlabel('Distance (km)'); grid on

% Glycogen vs distance, one curve per intake
nexttile; hold on
for k = 1:numel(Rin_list)
    plot(profs{k}.cum_dist_m/1000, profs{k}.glycogen_g, 'o-', 'LineWidth', 1.5, ...
        'DisplayName', sprintf('Rin = %g g/h', Rin_list(k)));
end
xlabel('Distance (km)'); ylabel('Glycogen (g)'); legend('Location', 'best'); grid on

% Glycogen vs time, one curve per intake
nexttile; hold on
for k = 1:numel(Rin_list)
    plot(profs{k}.cum_time_s/3600, profs{k}.glycogen_g, 'o-', 'LineWidth', 1.5, ...
        'DisplayName', sprintf('Rin = %g g/h', Rin_list(k)));
end
xlabel('Time (h)'); ylabel('Glycogen (g)'); legend('Location', 'best'); grid on

% Walking zones (red) on the speed profile
nexttile; hold on
stairs(x0, [speed_kmh; speed_kmh(end)], 'LineWidth', 1.5, 'DisplayName', 'Speed');
yl = ylim;
area(xs, yl(1) + ys * (yl(2) - yl(1)), yl(1), 'FaceColor', 'r', 'FaceAlpha', 0.15, ...
    'EdgeColor', 'none', 'DisplayName', 'Walking');
ylim(yl);
xlabel('Distance (km)'); ylabel('Speed (km/h)'); legend('Location', 'best'); grid on

% Passage times: pace per segment and cumulative time
nexttile;
yyaxis left
stairs(x0, [pace; pace(end)], 'LineWidth', 1.5); ylabel('Pace (min/km)');
yyaxis right
plot(prof.cum_dist_m/1000, prof.cum_time_s/3600, 'o-', 'LineWidth', 1.5); ylabel('Cumulative time (h)');
xlabel('Distance (km)'); grid on







% ---------- Local functions ----------

function make_plot(x, y, xlab, ylab)
plot(x, y, 'b-');
xlabel(xlab);
ylabel(ylab);
end
