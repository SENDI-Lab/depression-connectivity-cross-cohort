% paper_table1_demographics.m
% Table 1 for the cross-dataset depression sFNC paper.
% Same group definitions and exclusions as the analysis scripts.
% Writes paper_table1_demographics.csv (sex reported as raw code counts
% so the coding can be checked, not assumed).
clear; clc;
cd('.');
rows = {};
addrow = @(ds, grp, age, sex) {ds, grp, numel(age), mean(age,'omitnan'), std(age,'omitnan'), min(age), max(age), ...
    strjoin(arrayfun(@(u) sprintf('%s:%d', string(u), sum(string(sex)==string(u))), unique(string(sex(~ismissing(string(sex)))))', 'UniformOutput', false), '; ')};

%% UKBB
load('UKBB_linked_clean.mat');

% Dec 2026 fix: UKBB_linked_clean.mat contains 700 participants entered twice with identical rows.
% Keep one row per participant (EID) before any group selection.
[~, iu_dedup] = unique(UKBB_clean.EID, 'stable'); UKBB_clean = UKBB_clean(iu_dedup, :);
fprintf('UKBB de-duplicated: %d unique participants\n', height(UKBB_clean));
read_ids = @(f) cell2mat(readcell(f, 'NumHeaderLines', 1));
ref = load('ukbb_reference_states_trial1.mat', 'sample_1000');
ex = ismember(UKBB_clean.EID, ref.sample_1000);
defs = {'Anhedonia_plus_Depmood','ukbb_anhedonia_n_depmood_id.xlsx'; 'Depmood_only','ukbb_depmood_only_id.xlsx'; ...
        'Anhedonia_only','ukbb_anhedonia_only_id.xlsx'; 'NoDEP_yesGP','ukbb_no_DEP_yes_gp_id.xlsx'; 'Healthy','ukbb_no_DEP_no_gp_id.xlsx'};
for d = 1:size(defs,1)
    m = ismember(UKBB_clean.EID, read_ids(defs{d,2})) & ~ex;
    rows(end+1,:) = addrow("UKBB", defs{d,1}, UKBB_clean.age(m), UKBB_clean.sex(m)); %#ok<SAGROW>
end
fprintf('UKBB site levels: %d\n', numel(unique(UKBB_clean.site)));
clear UKBB_clean

%% MDD-China
c = {'./data/MDD_cohort/MDD_China.mat','./Downloads/MDD/MDD_China.mat'};
M = load(c{find(cellfun(@isfile,c),1)});
v = ~isnan(M.demo.Age) & ~isnan(M.demo.Sex) & ~isnan(M.demo.Dx);
dm = M.demo(v,:);
rows(end+1,:) = addrow("MDD-China", "MDD", dm.Age(dm.Dx==1), dm.Sex(dm.Dx==1));
rows(end+1,:) = addrow("MDD-China", "HC",  dm.Age(dm.Dx==0), dm.Sex(dm.Dx==0));
fprintf('MDD-China HamD (MDD): mean %.1f sd %.1f, n nonmissing %d\n', mean(dm.HamD(dm.Dx==1),'omitnan'), std(dm.HamD(dm.Dx==1),'omitnan'), sum(~isnan(dm.HamD(dm.Dx==1))));
fprintf('MDD-China sites: %s\n', mat2str(unique(dm.Site)'));

%% HCP-YA
S = load('MASTERDATABASE_HCP_YA_sFNC_DepressionOnly.mat', 'MASTERDATABASE_HCP_YA_sFNC');
T = S.MASTERDATABASE_HCP_YA_sFNC.Table;
g = {'Lifetime MDE+', T.SSAGA_Depressive_Ep==5; 'Lifetime MDE-', T.SSAGA_Depressive_Ep==1; ...
     'ASR elevated (T>=70)', T.DSM_Depr_T>=70; 'ASR below 65', T.DSM_Depr_T<65; 'All', true(height(T),1)};
for k = 1:size(g,1)
    rows(end+1,:) = addrow("HCP-YA", g{k,1}, T.Age_in_Yrs(g{k,2}), T.Sex(g{k,2})); %#ok<SAGROW>
end

R = cell2table(rows, 'VariableNames', {'dataset','group','N','age_mean','age_sd','age_min','age_max','sex_code_counts'});
writetable(R, 'paper_table1_demographics.csv');
disp(R);
