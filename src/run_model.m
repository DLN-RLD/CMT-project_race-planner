addpath("bin");
force_rebuild = false; % Passer a false une fois le code C stabilise
if force_rebuild || ~isfile(fullfile("bin", "mex_solver." + mexext))
    mex -R2018a src/codeC/mex_solver.c src/codeC/model.c -Isrc/codeC -outdir bin
end

% Parcours (from gpx2table)
slopes    = clean_table.slopes;
distances = clean_table.distances;



% Profil coureur
runner.mass            = 68.0; % [kg]
runner.vma             = 18.0; % [km/h]
runner.G0              = compute_G0(runner.mass,1); %Inputs:
                                                    % mass          - Runner body mass [kg] (> 0)
                                                    % loading_level - Carbohydrate loading level in [0, 1] (default: 0)
                                                    %       0 = normal diet (rho_l = 195, rho_m = 80 kcal/kg)
                                                    %       1 = maximal supercompensation (rho_l = 360, rho_m = 144 kcal/kg)
runner.endurance_index = compute_endurance_index(runner.vma, 10000, 41*60 + 30); % VMA [km/h], dist [m], temps [s]
runner.Rmax_h          = 90.0;    % 60 : glucose seul | 90 : mix glucose + fructose [g/h]
runner.v_downhill_max  = 0; % 0 = desactive | ex. 18/3.6 pour brider a 18 km/h [m/s]
                                  % 10 km/h pour amateur, 12 km/h pour
                                  % entrainé, 14 km/h pour élite (déduit de
                                  % test_downhill)

% Comparaison des strategies glucidiques
Rin_list  = [0; 30; 60; 90];
n_cases   = length(Rin_list);

temps_str = strings(n_cases, 1);
I_opt_pct = zeros(n_cases, 1);
G_fin_g   = zeros(n_cases, 1);
limite    = strings(n_cases, 1);

tables_for_plots = cell(n_cases, 1); % a cell array can contain any types (here, tables)

for k = 1:n_cases
    runner.Rin_h = Rin_list(k);
    [I_k, t_k, G_fin_k, prof_k] = mex_solver(distances, slopes, runner);

    temps_str(k) = string(duration(0, 0, round(t_k)));
    I_opt_pct(k) = round(100 * I_k, 1);
    G_fin_g(k)   = round(G_fin_k, 1);
    limite(k)    = string(prof_k.limiting_factor);

    % tables required for plots
    tables_for_plots{k} = table(prof_k.cum_dist_m, prof_k.cum_time_s, prof_k.speed_ms, prof_k.is_walking, prof_k.local_intensity, prof_k.glycogen_g, ...
        'VariableNames', {'CumDist_m','CumTime_s','Speed_ms', 'Walking','Intensity','Glycogen_g'});
end

T = table(Rin_list, temps_str, I_opt_pct, G_fin_g, limite, ...
    'VariableNames', {'Rin_g_h', 'Temps', 'I_opt_pct', 'G_final_g', 'Limite'});

function G0 = compute_G0(mass, loading_level)
% COMPUTE_G0 Estimates the initial accessible glycogen store G0 [g].
%   Anthropometric model based on Rapoport (2010, Eq. 5).
%
%   Inputs:
%     mass          - Runner body mass [kg] (> 0)
%     loading_level - Carbohydrate loading level in [0, 1] (default: 0)
%                     0 = normal diet (rho_l = 195, rho_m = 80 kcal/kg)
%                     1 = maximal supercompensation (rho_l = 360, rho_m = 144 kcal/kg)
%
%   Output:
%     G0            - Initial accessible glycogen store (liver + leg muscles) [g]


    % Physiological constants (Rapoport, 2010)
    m_liver   = 0.025;  % Liver mass fraction [-] (2.5%)
    m_legs    = 0.205;  % Leg muscle mass fraction [-] (mean of 18.0-22.5% F and 14.0-27.5% M)
    rho_c     = 4.0;    % Carbohydrate energy density [kcal/g]

    rho_l_min = 195.0;  % Normal liver glycogen density [kcal/kg]
    rho_l_max = 360.0;  % Maximal liver glycogen density [kcal/kg]
    rho_m_min = 80.0;   % Normal leg muscle glycogen density [kcal/kg]
    rho_m_max = 144.0;  % Maximal leg muscle glycogen density [kcal/kg]

    % Linear interpolation between normal state (0) and maximal carb-loading (1)
    rho_l = rho_l_min + loading_level * (rho_l_max - rho_l_min);
    rho_m = rho_m_min + loading_level * (rho_m_max - rho_m_min);

    % Total accessible glycogen store [g]
    G0 = mass * (m_liver * rho_l + m_legs * rho_m) / rho_c;
end

function E = compute_endurance_index(vma_kmh, ref_dist_m, ref_time_s)
% COMPUTE_ENDURANCE_INDEX Estimates the Peronnet & Thibault (1989) endurance index E [U_ec].
%   Direct inversion from known VMA and one flat reference race performance (Eq. 11, p. 455),
%   using the flat RE3 metabolic power model (Looney, Hoogkamer & Kram, 2026) for consistency
%   with model.c.
%
%   Inputs:
%     vma_kmh    - Maximal aerobic speed on flat terrain [km/h] (> 0)
%     ref_dist_m - Reference flat race distance [m] (> 0, recommended: 5 km to half-marathon)
%     ref_time_s - Reference flat race time [s] (> 420 s)
%
%   Output:
%     E          - Endurance index [% MAP per unit ln(T/T_MAP), negative]

T_map = 420.0; % Sustaining time at 100% MAP [s] (Peronnet & Thibault, 1989)

if vma_kmh <= 0 || ref_dist_m <= 0
    error('vma_kmh and ref_dist_m must be strictly positive.');
end
if ref_time_s <= T_map
    error('ref_time_s must be strictly greater than T_MAP (420 s).');
end

% Convert speeds to m/s
vma_ms = vma_kmh / 3.6;
v_ref  = ref_dist_m / ref_time_s;

if v_ref >= vma_ms
    error('Reference race speed (%.2f km/h) must be lower than VMA (%.2f km/h).', ...
        v_ref * 3.6, vma_kmh);
end

% Flat running metabolic power via RE3 [W/kg]
M_max = 4.43 + 1.51 * vma_ms + 0.37 * vma_ms^2;
M_ref = 4.43 + 1.51 * v_ref  + 0.37 * v_ref^2;

% Relative intensity and inversion of Peronnet & Thibault (1989)
I_ref = M_ref / M_max;
E     = 100.0 * (I_ref - 1.0) / log(ref_time_s / T_map);
if E < -12 || E > -3
    warning('Unrealistic E = %.2f: check VMA vs reference race.', E); 
end

end