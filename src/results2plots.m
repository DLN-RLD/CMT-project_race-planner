close all;

% Reference runner (defined in run_model.m)
base_runner = runner;

% FIGURE 1: glycogen stock during the race, one curve per carbohydrate intake
f1 = figure(1);
hold on
colors = parula(numel(Rin_list));            % one color per strategy
for k = 1:numel(Rin_list)
    plot(tables_for_plots{k}.CumTime_s/3600, tables_for_plots{k}.Glycogen_g, 'Color', colors(k, :), 'LineWidth', 1.5, ...
        'DisplayName', sprintf('%g g/h', Rin_list(k)));
end
yline(base_runner.G0, 'k:', 'G0', 'LabelHorizontalAlignment', 'left', ...
    'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');   % starting stock
yline(0, 'k--', 'HandleVisibility', 'off');                            % empty stock
xlabel('Time (h)'); ylabel('Glycogen stock (g)');
legend('Location', 'eastoutside'); grid on
title('Glycogen stock for each carbohydrate intake strategy');
hold off
saveas(f1, 'results/glycogen_per_strategy.png');

% FIGURE 2: effect of each parameter on the total time
course_scale = 1;       % 1 = the course as it is; try 5 for a long race, where glycogen can become limiting
pct_list     = -30:10:30;                                        % change applied to each parameter (%)

% Reference runner: the runner of run_model.m (every parameter must be non-zero)
ref = base_runner;

pnames  = {'mass', 'vma', 'G0', 'Rin_h', 'endurance_index'};
markers = {'o', 's', '^', 'd', 'x'};                             % different markers: curves can overlap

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

f2 = figure(2);
hold on
for p = 1:numel(pnames)
    plot(pct_list, ratio(p, :), [markers{p} '-'], 'LineWidth', 1.5, 'DisplayName', pnames{p});
end
xline(0, 'k:', 'HandleVisibility', 'off');
yline(1, 'k:', 'HandleVisibility', 'off');
xticks(pct_list); xticklabels(compose('%+g%%', pct_list));
xlabel('Change of the parameter (%)'); ylabel('New time / reference time');
legend('Location', 'eastoutside', 'Interpreter', 'none'); grid on
title(sprintf('Effect of each parameter on the total time (reference time: %s)', ...
    string(duration(0, 0, round(t_ref)))));
hold off
saveas(f2, 'results/parameter_sensitivity.png');

% FIGURE 3: recommended pace along the course
[~, ~, ~, prof] = mex_solver(distances, slopes, base_runner);
x0        = [0; cumsum(distances)] / 1000;      % segment edges (km), n+1 values
walk      = prof.is_walking(:)' > 0.5;          % row vector, true = walking
seg_time  = diff([0; prof.cum_time_s(:)]);      % duration of each segment (s)
pace      = seg_time ./ (distances/1000) / 60;  % pace (min/km)

% Coordinates used to shade the walking segments
xs = reshape([x0(1:end-1)'; x0(2:end)'], [], 1);
ys = reshape([walk; walk], [], 1);              % 0 or 1, same length as xs

f3 = figure(3);
hold on
stairs(x0, [pace; pace(end)], 'LineWidth', 1.5, 'DisplayName', 'Pace (min/km)');
yl = ylim;
area(xs, yl(1) + ys * (yl(2) - yl(1)), yl(1), 'FaceColor', 'r', 'FaceAlpha', 0.15, ...
    'EdgeColor', 'none', 'DisplayName', 'Walking');
ylim(yl);
xlabel('Distance (km)'); ylabel('Pace (min/km)'); legend('Location', 'northwest'); grid on
title('Recommended pace along the course');
hold off
saveas(f3, 'results/pace_per_segment.png');

% FIGURE 4: speed and pace to hold at each slope (taken from the race itself, same runner as figure 3)
v_kmh     = prof.speed_ms(:) * 3.6;
slope_pct = slopes(:) * 100;
keep      = abs(slope_pct) <= 45;               % validity domain of the model (slopes are clamped at +/-45 %)
slope_pct = slope_pct(keep);
v_kmh     = v_kmh(keep);
pace_min_km = 60 ./ v_kmh;

f4 = figure(4);
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile; plot(slope_pct, v_kmh, 'b.'); grid on
xlabel('Slope (%)'); ylabel('Speed (km/h)'); title('Speed to hold at each slope')
nexttile; plot(slope_pct, pace_min_km, 'b.'); grid on
xlabel('Slope (%)'); ylabel('Pace (min/km)')
saveas(f4, 'results/speed_vs_slope.png');
