clear; clc; close all;

cd(fileparts(fileparts(fileparts(mfilename('fullpath')))));
addpath('src', 'bin');
dossier = 'src/model_validation/data';

%% ---- Paramètres (valeurs par défaut de run_model.m, sauf Rin_h) ----
alpha          = 0.05;   % seuil du test de Student
loading_level  = 1;      % comme run_model.m (supercompensation max)
Rin_h          = 90;     % apport en glucides [g/h] (le même pour tous les coureurs)
Rmax_h         = 90;     % comme run_model.m
v_downhill_max = 0;      % 0 = plafond de vitesse en descente désactivé (comme run_model.m)
endurance_index = -5;

% Glycogène initial G0 : mêmes formules et constantes que compute_G0 dans run_model.m
m_liver = 0.025;  m_legs = 0.205;  rho_c = 4.0;
rho_l = 195.0 + loading_level * (360.0 - 195.0);   % foie  [g de glycogène par kg de tissu]
rho_m =  80.0 + loading_level * (144.0 -  80.0);   % muscles des jambes

% Compile le solveur C si besoin (comme run_model.m)
if ~exist(fullfile('bin', ['mex_solver.' mexext]), 'file')
    mex -R2018a src/codeC/mex_solver.c src/codeC/model.c -Isrc/codeC -outdir bin
end

%% ---- Lecture du tableau des coureurs ----
T = readtable(fullfile(dossier, 'races.csv'), 'TextType', 'string');
n = height(T);
t_pred = zeros(n, 1);

%% ---- Boucle sur les coureurs (on ne relit un GPX que si la course change) ----
last_race = "";
for i = 1:n
    if T.race_id(i) ~= last_race
        gpxFile = char(fullfile(dossier, 'gpx_files', T.race_id(i) + ".gpx"));
        gpx2table;                          % crée clean_table (slopes, distances)
        slopes    = clean_table.slopes;
        distances = clean_table.distances;
        last_race = T.race_id(i);
    end

    % Coureur (mêmes champs que run_model.m)
    runner.mass            = T.weight_kg(i);
    runner.vma             = T.vma_kmh(i);
    runner.G0              = runner.mass * (m_liver*rho_l + m_legs*rho_m) / rho_c;   % glycogène initial [g]
    runner.endurance_index = endurance_index;
    runner.Rin_h           = Rin_h;
    runner.Rmax_h          = Rmax_h;
    runner.v_downhill_max  = v_downhill_max;

    [~, t_tot] = mex_solver(distances, slopes, runner);
    t_pred(i) = t_tot;
end

%% ---- Erreurs en % : (prédit - réel) / réel   (>0 : modèle trop lent, <0 : trop rapide) ----
err = 100 * (t_pred - T.t_real_s) ./ T.t_real_s;

%% ---- Résultats par coureur ----
fprintf('Résultats par coureur');
for i = 1:n
    fprintf('%-22s %-24s réel %6.1f min  prédit %6.1f min  erreur %+6.1f %%\n', ...
        T.runner(i), T.race(i), T.t_real_s(i)/60, t_pred(i)/60, err(i));
end

%% ---- Statistiques par groupe, puis général ----
groupes = unique(T.group, 'stable');
fprintf('Erreurs par groupe (test de Student, H0 : erreur moyenne = 0, alpha = %.0f %%)\n', 100*alpha);
fprintf('%-18s %3s %12s %12s %8s %8s   %s\n', 'Groupe', 'n', 'Moy [%]', 'Moy |.| [%]', 't', 'p', 'Conclusion');

n_groupes = numel(groupes);
moy = zeros(n_groupes+1, 1);
ic = zeros(n_groupes+1, 1);
moy_abs = zeros(n_groupes+1, 1);
noms = [groupes; "Général"]; % add "General" to a new line in "names"
for g = 1:n_groupes+1
    if g <= n_groupes
        e = err(T.group == groupes(g));
    else
        e = err;                                  % tous les coureurs
    end
    m  = numel(e);
    moyenne = mean(e);
    ecart   = std(e);                             % écart-type (n-1)
    t_stat  = moyenne / (ecart / sqrt(m));        % statistique de Student
    ddl     = m - 1;
    p_val   = betainc(ddl / (ddl + t_stat^2), ddl/2, 0.5);   % p-value bilatérale
    demi_ic = tinv(1 - alpha/2, ddl) * ecart / sqrt(m);      % demi-largeur de l'IC à 95 %

    if p_val < alpha
        concl = 'biais significatif';
    else
        concl = 'pas de biais détecté';
    end
    fprintf('%-18s %3d %+12.2f %12.2f %8.2f %8.3f   %s\n', noms(g), m, moyenne, mean(abs(e)), t_stat, p_val, concl);

    moy(g) = moyenne;  ic(g) = demi_ic;  moy_abs(g) = mean(abs(e));
end

%% ---- Contrôle de cohérence de la limite glycogène (groupe "Plat long" uniquement) ----
% Pour chaque coureur, on fait varier l'apport en glucides Rin de 0 à 120 g/h et on cherche
% celui qui redonne le temps réel. Un apport réaliste (environ 40-90 g/h) = cohérent.
Rin_liste = 0:5:120;
idx = find(T.group == "Plat long");
fprintf('\n=== Plat long : quel apport en glucides redonne le temps réel ? ===\n');
fprintf('%-18s %10s %10s %10s %12s\n', 'Coureur', 'err 0 g/h', 'err 30 g/h', 'err 60 g/h', 'Rin ajusté');
Rin_ajuste = zeros(numel(idx), 1);
for k = 1:numel(idx)
    i = idx(k);
    gpxFile = char(fullfile(dossier, 'gpx_files', T.race_id(i) + ".gpx"));
    gpx2table;
    slopes = clean_table.slopes;  distances = clean_table.distances;

    runner.mass            = T.weight_kg(i);
    runner.vma             = T.vma_kmh(i);
    runner.G0              = runner.mass * (m_liver*rho_l + m_legs*rho_m) / rho_c;   % glycogène initial [g]
    runner.endurance_index = endurance_index;
    runner.Rmax_h          = Rmax_h;
    runner.v_downhill_max  = v_downhill_max;

    erreurs_Rin = zeros(size(Rin_liste));
    for j = 1:numel(Rin_liste)
        runner.Rin_h = Rin_liste(j);
        [~, t_tot] = mex_solver(distances, slopes, runner);
        erreurs_Rin(j) = 100 * (t_tot - T.t_real_s(i)) / T.t_real_s(i);
    end
    [~, jmin] = min(abs(erreurs_Rin));            % apport qui donne l'erreur la plus petite
    Rin_ajuste(k) = Rin_liste(jmin);
    fprintf('%-18s %+9.1f%% %+9.1f%% %+9.1f%% %9d g/h  (erreur restante %+.1f %%)\n', T.runner(i), ...
        erreurs_Rin(Rin_liste == 0), erreurs_Rin(Rin_liste == 30), erreurs_Rin(Rin_liste == 60), ...
        Rin_ajuste(k), erreurs_Rin(jmin));
end
fprintf('Lecture : si Rin ajusté est entre 40 et 90 g/h, le modèle est cohérent avec une nutrition réaliste.\n');
fprintf('Si l''erreur restante reste grande, aucun apport ne corrige : l''écart vient de la limite aérobie.\n');

%% ---- Graphiques ----
if ~exist('results', 'dir'), mkdir('results'); end

% Figure 1 : erreur de chaque coureur
f1 = figure('Name', 'Erreur par coureur', 'Position', [100 100 1000 450]);
bar(err); hold on;
plot([0 n+1], [0 0], 'k-');
set(gca, 'XTick', 1:n, 'XTickLabel', cellstr(T.runner), 'XTickLabelRotation', 60);
ylabel('Erreur sur le temps [%]  (>0 : modèle trop lent)');
title('Erreur de prédiction pour chaque coureur');
grid on;
saveas(f1, fullfile('results', 'validation_erreur_par_coureur.png'));

% Figure 2 : erreur moyenne par groupe (barres d'erreur = IC à 95 %) et erreur absolue moyenne
f2 = figure('Name', 'Erreur par groupe', 'Position', [100 100 800 450]);
x = 1:n_groupes+1;
bar(x - 0.15, moy, 0.3); hold on;
bar(x + 0.15, moy_abs, 0.3);
errorbar(x - 0.15, moy, ic, 'k.', 'LineWidth', 1.2);
plot([0 n_groupes+2], [0 0], 'k-');
set(gca, 'XTick', x, 'XTickLabel', cellstr(noms));
ylabel('Erreur [%]');
legend('Erreur moyenne (avec IC 95 %)', 'Erreur absolue moyenne', 'Location', 'best');
title('Erreur de prédiction par groupe');
grid on;
saveas(f2, fullfile('results', 'validation_erreur_par_groupe.png'));
