%% validate_model.m
% Compare le temps prédit par le modèle avec le temps réel de 30 coureurs.
% Pour chaque groupe de courses, puis pour tous les coureurs ensemble, on calcule :
%   - l'erreur moyenne (montre si le modèle se trompe toujours dans le même sens)
%   - l'erreur absolue moyenne (montre de combien on se trompe à chaque fois)
%   - un test de Student (H0 : l'erreur moyenne vaut 0), avec alpha = 5 %
% Il suffit d'ouvrir ce fichier dans MATLAB et de cliquer sur Run.

clear; clc; close all;

%% 1. Aller dans le dossier du projet (deux dossiers au-dessus de ce fichier)
cd(fileparts(mfilename('fullpath')));   % on est maintenant dans : CMT-project_race-planner/src/model_validation
cd ..                                   % on est maintenant dans : CMT-project_race-planner/src
cd ..                                   % on est maintenant dans : CMT-project_race-planner (le dossier du projet)
addpath('src', 'bin');
dossier = 'src/model_validation/data';  % contient races.csv et gpx_files

%% 2. Parameters
alpha = 0.05;            % seuil du test de Student (5 %)
endurance_index = -7.5;  % indice de Peronnet-Thibault : -5 = très bonne endurance, -10 = endurance faible
Rin_h = 60;              % apport en glucides [g/h], le même pour tous (Jeukendrup : 60 à 90 g/h)
Rmax_h = 90;             % oxydation maximale des glucides [g/h], comme run_model.m
v_downhill_max = 0;      % 0 = pas de limite de vitesse en descente, comme run_model.m
loading_level = 1;       % 1 = réserves de glycogène maximales, comme run_model.m

% Glycogène initial G0 : même formule et mêmes constantes que compute_G0 dans run_model.m (Rapoport, 2010)
m_liver = 0.025;         % le foie représente 2,5 % de la masse du corps
m_legs = 0.205;          % les muscles des jambes représentent 20,5 % de la masse du corps
rho_c = 4.0;             % énergie contenue dans 1 g de glucide [kcal/g]
rho_l = 195.0 + loading_level * (360.0 - 195.0);   % énergie stockée dans 1 kg de foie [kcal/kg]
rho_m = 80.0 + loading_level * (144.0 - 80.0);     % énergie stockée dans 1 kg de muscle de jambe [kcal/kg]

% Compile le solveur C si le fichier compilé n'existe pas encore
fichier_mex = ['bin/mex_solver.' mexext];
if exist(fichier_mex, 'file') == 0
    mex -R2018a src/codeC/mex_solver.c src/codeC/model.c -Isrc/codeC -outdir bin
end

%% 3. Lecture du tableau des coureurs
T = readtable([dossier '/races.csv']);
n = height(T);           % nombre de coureurs
t_reel = T.t_real_s;     % temps réels [s]

%% 4. Boucle sur tous les coureurs : prédiction du temps
t_pred = zeros(n, 1);    % temps prédits [s]
limite = strings(n, 1);  % limite qui décide : "aerobic" ou "glycogen"
pentes = cell(n, 1);     % pentes de chaque course (gardées pour la section 7)
longueurs = cell(n, 1);  % longueurs des segments de chaque course (gardées pour la section 7)

for i = 1:n
    % fichier GPX de la course de ce coureur
    gpxFile = [dossier '/gpx_files/' T.race_id{i} '.gpx'];
    gpx2table;                          % crée clean_table
    slopes = clean_table.slopes;
    distances = clean_table.distances;
    pentes{i} = slopes;
    longueurs{i} = distances;

    % Coureur (mêmes champs que dans run_model.m)
    runner.mass = T.weight_kg(i);
    runner.vma = T.vma_kmh(i);
    runner.G0 = runner.mass * (m_liver*rho_l + m_legs*rho_m) / rho_c;
    runner.endurance_index = endurance_index;
    runner.Rin_h = Rin_h;
    runner.Rmax_h = Rmax_h;
    runner.v_downhill_max = v_downhill_max;

    % Lancer le modèle. Sorties : intensité, temps total [s], glycogène final, profil de la course
    [I_opt, t_tot, G_final, profil] = mex_solver(distances, slopes, runner);
    t_pred(i) = t_tot;
    limite(i) = string(profil.limiting_factor);
end

%% 5. Erreur de chaque coureur, en %
% erreur > 0 : le modèle est trop lent, erreur < 0 : le modèle est trop rapide
err = zeros(n, 1);
for i = 1:n
    err(i) = 100 * (t_pred(i) - t_reel(i)) / t_reel(i);
end

% Tableau des résultats (les temps sont en minutes)
Resultats = table(T.runner, T.group, round(t_reel/60, 1), round(t_pred/60, 1), round(err, 1), limite, ...
    'VariableNames', {'Coureur', 'Groupe', 'Reel_min', 'Predit_min', 'Erreur_pct', 'Limite'});
disp('Résultats pour chaque coureur :')
disp(Resultats)

%% 6. Statistiques par groupe, puis pour tous les coureurs
groupes = unique(T.group, 'stable');    % liste des noms de groupes différents, dans l'ordre du fichier
nG = length(groupes);                   % nombre de groupes
noms = [groupes; {'Tous'}];             % la dernière ligne est pour tous les coureurs

nb = zeros(nG+1, 1);                    % nombre de coureurs
moy = zeros(nG+1, 1);                   % erreur moyenne
moy_abs = zeros(nG+1, 1);               % erreur absolue moyenne
t_stat = zeros(nG+1, 1);                % statistique de Student observée
t_c = zeros(nG+1, 1);                   % valeur critique de Student
p_val = zeros(nG+1, 1);                 % p-value
ic = zeros(nG+1, 1);                    % demi-largeur de l'intervalle de confiance à 95 %
conclusion = cell(nG+1, 1);             % texte de la conclusion

for g = 1:nG+1
    % e = erreurs des coureurs de ce groupe
    if g == nG+1
        e = err;                        % dernière ligne : tous les coureurs
    else
        e = [];
        for i = 1:n
            if strcmp(T.group{i}, groupes{g}) == 1
                e = [e; err(i)];        % ajoute l'erreur du coureur i à la liste
            end
        end
    end

    % Test de Student sur la moyenne (variance inconnue), comme dans le cours.
    % H0 : mu = mu0 avec mu0 = 0 (l'erreur moyenne du modèle est nulle)
    m = length(e);                          % nombre de coureurs du groupe
    moyenne = mean(e);                      % moyenne empirique
    S = std(e);                             % écart-type empirique (division par m-1)
    t_obs = moyenne / (S / sqrt(m));        % T observé = (moyenne - mu0) / (S / racine(n))
    t_crit = tinv(1 - alpha/2, m - 1);      % quantile t_{n-1, 1-alpha/2} de la loi de Student
    p_obs = 2 * (1 - tcdf(abs(t_obs), m - 1));   % p-valeur bilatérale : Pr(|T| >= |t_obs|)
    demi_ic = t_crit * S / sqrt(m);         % intervalle de confiance : moyenne +- t_crit * S / racine(n)

    nb(g) = m;
    moy(g) = moyenne;
    moy_abs(g) = mean(abs(e));
    t_stat(g) = t_obs;
    t_c(g) = t_crit;
    p_val(g) = p_obs;
    ic(g) = demi_ic;
    % Approche 1 : on rejette H0 si |t_obs| > t_crit (l'approche 2, p_obs < alpha, donne la même réponse)
    if abs(t_obs) > t_crit
        conclusion{g} = 'biais significatif';
    else
        conclusion{g} = 'pas de biais détecté';
    end
end

Stats = table(noms, nb, round(moy, 2), round(moy_abs, 2), round(t_stat, 2), round(t_c, 2), round(p_val, 3), conclusion, ...
    'VariableNames', {'Groupe', 'n', 'Erreur_moyenne', 'Erreur_abs_moyenne', 't_obs', 't_crit', 'p', 'Conclusion'});
disp('Erreurs par groupe (en %), test de Student avec H0 : erreur moyenne = 0')
disp(Stats)

%% 7. Incertitude sur les paramètres estimés (méthode de Monte-Carlo)
% La VMA, la masse, l'indice d'endurance E et l'apport Rin sont estimés, pas mesurés.
% Pour chaque coureur, on les fait varier au hasard N fois, et on regarde si le temps réel
% tombe dans l'intervalle des temps prédits (de 2,5 % à 97,5 % des tirages).
rng(1);                       % fixe le hasard pour retrouver les mêmes résultats à chaque fois
N = 200;                      % nombre de tirages par coureur
sd_vma = 0.05;                % incertitude sur la VMA : 5 % (écart-type relatif)
sd_masse = 3;                 % incertitude sur la masse : 3 kg (écart-type)
E_min = -10;  E_max = -5;     % l'indice d'endurance est tiré au hasard entre -10 et -5
Rin_min = 30;  Rin_max = 90;  % l'apport en glucides est tiré au hasard entre 30 et 90 g/h

t_bas = zeros(n, 1);          % limite basse de l'intervalle de temps [s]
t_haut = zeros(n, 1);         % limite haute de l'intervalle de temps [s]
dedans = zeros(n, 1);         % 1 si le temps réel est dans l'intervalle, 0 sinon

for i = 1:n
    t_sim = zeros(N, 1);
    for k = 1:N
        runner.mass = T.weight_kg(i) + sd_masse * randn;      % randn : tirage de loi normale N(0,1)
        runner.vma = T.vma_kmh(i) * (1 + sd_vma * randn);
        runner.G0 = runner.mass * (m_liver*rho_l + m_legs*rho_m) / rho_c;
        runner.endurance_index = E_min + (E_max - E_min) * rand;   % rand : tirage uniforme entre 0 et 1
        runner.Rin_h = Rin_min + (Rin_max - Rin_min) * rand;
        runner.Rmax_h = Rmax_h;
        runner.v_downhill_max = v_downhill_max;
        [I_opt, t_tot] = mex_solver(longueurs{i}, pentes{i}, runner);
        t_sim(k) = t_tot;
    end
    t_sim = sort(t_sim);                      % classe les temps du plus petit au plus grand
    t_bas(i) = t_sim(round(0.025 * N));       % 2,5 % des tirages sont plus rapides
    t_haut(i) = t_sim(round(0.975 * N));      % 2,5 % des tirages sont plus lents
    if t_reel(i) >= t_bas(i) && t_reel(i) <= t_haut(i)    % && veut dire "et"
        dedans(i) = 1;
    end
end

Incertitude = table(T.runner, T.group, round(t_bas/60, 1), round(t_reel/60, 1), round(t_haut/60, 1), dedans, ...
    'VariableNames', {'Coureur', 'Groupe', 'Bas_min', 'Reel_min', 'Haut_min', 'Dedans'});
disp('Intervalle des temps prédits (95 %) et temps réel :')
disp(Incertitude)

% Nombre de coureurs dont le temps réel est dans l'intervalle, pour chaque groupe
nb_dedans = zeros(nG+1, 1);
for g = 1:nG+1
    for i = 1:n
        if g == nG+1 || strcmp(T.group{i}, groupes{g}) == 1
            nb_dedans(g) = nb_dedans(g) + dedans(i);
        end
    end
end
Couverture = table(noms, nb, nb_dedans, 'VariableNames', {'Groupe', 'n', 'Dans_intervalle'});
disp('Nombre de coureurs dont le temps réel est dans l''intervalle :')
disp(Couverture)

%% 8. Graphiques
if exist('results', 'dir') == 0
    mkdir('results');
end

% Figure 1 : erreur de chaque coureur
f1 = figure;
bar(err);
hold on;
plot([0 n+1], [0 0], 'k-');
set(gca, 'XTick', 1:n, 'XTickLabel', T.runner, 'XTickLabelRotation', 60);
ylabel('Erreur sur le temps [%] (> 0 : modèle trop lent)');
title('Erreur pour chaque coureur');
grid on;
saveas(f1, 'results/validation_erreur_par_coureur.png');

% Figure 2 : erreur moyenne et erreur absolue moyenne de chaque groupe
f2 = figure;
x = 1:nG+1;
bar(x - 0.15, moy, 0.3);
hold on;
bar(x + 0.15, moy_abs, 0.3);
errorbar(x - 0.15, moy, ic, 'k.');      % barres d'erreur = intervalle de confiance à 95 %
plot([0 nG+2], [0 0], 'k-');
set(gca, 'XTick', x, 'XTickLabel', noms);
ylabel('Erreur [%]');
legend('Erreur moyenne (avec intervalle à 95 %)', 'Erreur absolue moyenne');
title('Erreur pour chaque groupe');
grid on;
saveas(f2, 'results/validation_erreur_par_groupe.png');
