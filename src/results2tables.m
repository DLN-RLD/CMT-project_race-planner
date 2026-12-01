% write_results.m
% Requires in workspace: T, tables_for_plots, Rin_list, n_cases, slopes, distances
% (all created by run_model.m / gpx2table.m)

if ~isfolder("results"), mkdir("results"); end

% 1. Summary by carbohydrate strategy (the table displayed by run_model)
writetable(T, fullfile("results", "summary_by_Rin.csv"));

% 2. Segment-by-segment profile, all strategies in one file (long format)
all_profiles = cell(n_cases, 1);

for k = 1:n_cases
    P        = tables_for_plots{k};
    seg_time = diff([0; P.CumTime_s]);                  % duration of each segment [s]

    all_profiles{k} = table( ...
        repmat(Rin_list(k), height(P), 1), ...          % Rin of this strategy [g/h]
        (1:height(P))', ...                             % segment number
        P.CumDist_m / 1000, ...                         % cumulative distance [km]
        P.CumTime_s, ...                                % cumulative time [s]
        seg_time, ...                                   % segment duration [s]
        P.Speed_ms * 3.6, ...                           % speed [km/h]
        seg_time ./ (distances / 1000) / 60, ...        % pace [min/km]
        slopes * 100, ...                               % slope [%]
        P.Walking, ...                                  % 1 = walking
        P.Intensity, ...                                % I_k = M_k / M_max
        P.Glycogen_g, ...                               % glycogen [g]
        'VariableNames', {'Rin_g_h', 'Segment', 'CumDist_km', 'CumTime_s', 'SegTime_s', ...
        'Speed_kmh', 'Pace_min_km', 'Slope_pct', 'Walking', 'Intensity', 'Glycogen_g'});
end

writetable(vertcat(all_profiles{:}), fullfile("results", "speed_results.csv"));

fprintf("Results written to %s\n", fullfile(pwd, "results"));