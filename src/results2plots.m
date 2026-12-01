addpath('test_mex');
test_mex; % imports the variables from test_mex.m

close all;

addpath("bin");
if ~isfile(fullfile("bin", "mex_solver." + mexext))
    mex -R2018a src/codeC/mex_solver.c src/codeC/model.c -Isrc/codeC -outdir bin
end

% ---------- Setup our "base" runner ----------
base_runner = runner;
base_runner.Rin_h = 0;

%%%%%%%%%%%% FIGURE 1 : Evaluating the model %%%%%%%%%%%%%

% ---------- Glycogen stock vs time: one run per intake strategy ----------
Rin_list = 0:30:90;                         % intake strategies (g/h): 0, 30, 60, 90
profs = cell(size(Rin_list));
for k = 1:numel(Rin_list)
    current_runner = base_runner;  current_runner.Rin_h = Rin_list(k);
    [~, ~, ~, profs{k}] = mex_solver(distances, slopes, current_runner);
end

% ---------- Plot ----------
figure(1);
hold on
colors = parula(numel(Rin_list));            % one color per strategy
for k = 1:numel(Rin_list)
    plot(profs{k}.cum_time_s/3600, profs{k}.glycogen_g, 'Color', colors(k, :), 'LineWidth', 1.5, ...
        'DisplayName', sprintf('%g g/h', Rin_list(k))); % sprintf() returns a list of all the intake strategies, followed by the string "g/h".
end
yline(base_runner.G0, 'k:', 'G0');           % starting stock
yline(0, 'k--');                             % empty stock
xlabel('Time (h)'); ylabel('Glycogen stock (g)');
legend('Location', 'eastoutside'); grid on
title('Glycogen stock for each carbohydrate intake strategy');
hold off

%%%%%%%%%%%% FIGURE 2 : Comparing the parameters %%%%%%%%%%%%%
course_scale = 1;       % 1 = the course as it is; try 5 for a long race, where glycogen can become limiting
pct_list     = -30:10:30;                                        % change applied to each parameter (%)

% Reference runner: every parameter must have a non-zero value
ref = base_runner;
ref.Rin_h = 80;                                                  % a base of 0 cannot vary by a percentage
if ~isfield(ref, 'endurance_index'), ref.endurance_index = -7.5;   end   % check DEFAULT_ENDURANCE_INDEX in model.h

pnames = {'mass', 'vma', 'G0', 'Rin_h', 'endurance_index'};

[~, t_ref] = mex_solver(distances * course_scale, slopes, ref);
ratio = zeros(numel(pnames), numel(pct_list));                   % new time / reference time
for p = 1:numel(pnames)
    for j = 1:numel(pct_list)
        current_runner = ref;
        current_runner.(pnames{p}) = ref.(pnames{p}) * (1 + pct_list(j)/100);
        [~, t_new] = mex_solver(distances * course_scale, slopes, current_runner);
        ratio(p, j) = t_new / t_ref;
    end
end

figure(2);
hold on
for p = 1:numel(pnames)
    plot(pct_list, ratio(p, :), 'o-', 'LineWidth', 1.5, 'DisplayName', pnames{p});
end
xline(0, 'k:');
yline(1, 'k:');
xticks(pct_list); xticklabels(compose('%+g%%', pct_list));
xlabel('Change of the parameter (%)'); ylabel('New time / reference time');
legend('Location', 'eastoutside', 'Interpreter', 'none'); grid on
title(sprintf('Effect of each parameter on the total time (reference time: %s)', ...
    string(duration(0, 0, round(t_ref)))));
hold off

%%%%%%%%%%%% FIGURE 3 : Information for the runner (race planner) %%%%%%%%%%%%%

% ---------- Data for figure 3 ----------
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

% ---------- Figure 3 : detailed profile of the reference course ----------
figure(3);
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');   % 2 columns = wide panels

% Glycogen vs distance, one curve per intake
nexttile; hold on
for k = 1:numel(Rin_list)
    plot(profs{k}.cum_dist_m/1000, profs{k}.glycogen_g, '-', 'LineWidth', 1.5, ...
        'DisplayName', sprintf('Rin = %g g/h', Rin_list(k)));
end
xlabel('Distance (km)'); ylabel('Glycogen (g)'); legend('Location', 'best'); grid on

% Glycogen vs time, one curve per intake
nexttile; hold on
for k = 1:numel(Rin_list)
    plot(profs{k}.cum_time_s/3600, profs{k}.glycogen_g, '-', 'LineWidth', 1.5, ...
        'DisplayName', sprintf('Rin = %g g/h', Rin_list(k)));
end
xlabel('Time (h)'); ylabel('Glycogen (g)'); legend('Location', 'best'); grid on

% Walking zones (red) on the speed profile
nexttile; hold on
stairs(x0, [pace; pace(end)], 'LineWidth', 1.5, 'DisplayName', 'Pace (min/km)');
yl = ylim;
area(xs, yl(1) + ys * (yl(2) - yl(1)), yl(1), 'FaceColor', 'r', 'FaceAlpha', 0.15, ...
    'EdgeColor', 'none', 'DisplayName', 'Walking');
ylim(yl);
xlabel('Distance (km)'); ylabel('Pace (min/km)'); legend('Location', 'best'); grid on

%%%%%%%%%%%% FIGURE 4 : Speed vs slope %%%%%%%%%%%%%

% ---------- Clean curve: one short segment per slope, runner is fresh ----------
slope_list = (-0.30:0.01:0.40)';                 % slopes as fractions (-30% ... +40%)
seg_len    = 100;                                % short segment (m), so fatigue stays negligible
v_ms   = zeros(size(slope_list));
v_walk = false(size(slope_list));
for k = 1:numel(slope_list)
    [~, ~, ~, p] = mex_solver(seg_len, slope_list(k), base_runner);
    v_ms(k)   = p.speed_ms(1);
    v_walk(k) = p.is_walking(1) > 0.5;
end
v_kmh = v_ms * 3.6;
pace_min_km = 60 ./ v_kmh;                       % min/km

figure(4);
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

% Speed vs slope
nexttile; hold on
plot(slope_list*100, v_kmh, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Fresh runner (model)');
plot(slope_list(v_walk)*100, v_kmh(v_walk), 'r.', 'MarkerSize', 14, 'DisplayName', 'Walking');
scatter(slopes*100, speed_kmh, 12, [0.5 0.5 0.5], 'filled', 'MarkerFaceAlpha', 0.4, ...
    'DisplayName', 'Segments of your course');
xline(0, 'k:');
xlabel('Slope (%)'); ylabel('Speed (km/h)');
legend('Location', 'best'); grid on
title('Speed to hold at each slope');

% Pace vs slope (easier to use while running)
nexttile; hold on
plot(slope_list*100, pace_min_km, 'b-', 'LineWidth', 1.5);
plot(slope_list(v_walk)*100, pace_min_km(v_walk), 'r.', 'MarkerSize', 14);
xline(0, 'k:');
xlabel('Slope (%)'); ylabel('Pace (min/km)'); grid on



% ---------- Local functions ----------

function make_plot(x, y, xlab, ylab)
plot(x, y, 'b-');
xlabel(xlab);
ylabel(ylab);
end
