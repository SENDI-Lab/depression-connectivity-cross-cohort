% ukbb_bmi_sensitivity.m
% UKBB BMI sensitivity analysis (Mo/Matt: BMI only as a supplementary sensitivity analysis).
% Primary comparison: anhedonia + depressed mood vs strict healthy, reference sample excluded.
% Models fit on the SAME participants (BMI non-missing):
%   M_noBMI: edge ~ group + age + age^2 + sex + site
%   M_BMI  : M_noBMI + BMI
% Edge level (BH-FDR across 1,378) and network level (28 pairs, BH-FDR across 28).
clear; clc;
cd('.');
load('UKBB_linked_clean.mat');   % UKBB_clean

% Dec 2026 fix: UKBB_linked_clean.mat contains 700 participants entered twice with identical rows.
% Keep one row per participant (EID) before any group selection.
[~, iu_dedup] = unique(UKBB_clean.EID, 'stable'); UKBB_clean = UKBB_clean(iu_dedup, :);
fprintf('UKBB de-duplicated: %d unique participants\n', height(UKBB_clean));
% BMI is not in UKBB_linked_clean; take it from UKBB_lifestyle_clean.mat (matched by EID)
L = load('UKBB_lifestyle_clean.mat', 'UKBB_life');
[tf, loc] = ismember(UKBB_clean.EID, L.UKBB_life.EID);
UKBB_clean.BMI_lifestyle = nan(height(UKBB_clean), 1);
UKBB_clean.BMI_lifestyle(tf) = double(L.UKBB_life.BMI(loc(tf)));
clear L
bmi_col = 'BMI_lifestyle';
read_ids = @(f) cell2mat(readcell(f, 'NumHeaderLines', 1));
id_dep = read_ids('ukbb_anhedonia_n_depmood_id.xlsx'); id_h = read_ids('ukbb_no_DEP_no_gp_id.xlsx');
ref = load('ukbb_reference_states_trial1.mat', 'sample_1000');
m = (ismember(UKBB_clean.EID, id_dep) | ismember(UKBB_clean.EID, id_h)) & ~ismember(UKBB_clean.EID, ref.sample_1000);
sub = UKBB_clean(m, :);
bmi = double(sub.(bmi_col));
fprintf('Using column %s: %d of %d participants have BMI (mean %.1f)\n', bmi_col, sum(~isnan(bmi)), height(sub), mean(bmi,'omitnan'));
k = ~isnan(bmi) & ~isnan(sub.age) & ~isnan(sub.sex);
sub = sub(k,:); bmi = bmi(k);
sfnc_cols = contains(sub.Properties.VariableNames, 'sfnc_');
F = table2array(sub(:, sfnc_cols));
g = double(ismember(sub.EID, id_dep));
a = sub.age - mean(sub.age); a2 = a.^2 - mean(a.^2);
sd = dummyvar(categorical(sub.site)); sd = sd(:,1:end-1);
X0 = [ones(height(sub),1), g, a, a2, sub.sex, sd];
X1 = [X0, bmi - mean(bmi)];
fprintf('N = %d (%d depressed, %d healthy)\n', numel(g), sum(g==1), sum(g==0));
fprintf('BMI depressed %.2f vs healthy %.2f\n', mean(bmi(g==1)), mean(bmi(g==0)));
% network-pair means
lab = readtable('sfnc_network_labels.csv'); ord = {'SCN','ADN','SMN','VSN','CCN','DMN','CBN'};
pn = strings(height(lab),1);
for e = 1:height(lab)
    x = lab.net_i{e}; y = lab.net_j{e};
    if find(strcmp(ord,x)) > find(strcmp(ord,y)), [x,y] = deal(y,x); end
    pn(e) = string(x) + "-" + string(y);
end
pairs = unique(pn, 'stable'); Fn = zeros(size(F,1), numel(pairs));
for p = 1:numel(pairs), Fn(:,p) = mean(F(:, pn == pairs(p)), 2); end
E = table(); N = table();
mods = {'without_BMI', X0; 'with_BMI', X1};
for i = 1:2
    [b, se, p] = ols_group(F, mods{i,2});
    E = [E; table((1:size(F,2))', repmat(string(mods{i,1}), size(F,2), 1), b, se, p, bh(p), ...
        'VariableNames', {'edge_idx','model','beta','se','p','q'})]; %#ok<AGROW>
    [b, se, p] = ols_group(Fn, mods{i,2});
    N = [N; table(pairs(:), repmat(string(mods{i,1}), numel(pairs), 1), b, se, p, bh(p), ...
        'VariableNames', {'network_pair','model','beta','se','p','q'})]; %#ok<AGROW>
    fprintf('%s: %d FDR-significant edges, %d significant network pairs\n', mods{i,1}, sum(bh(ols_group_p(F, mods{i,2})) < .05), sum(N.q(N.model==mods{i,1}) < .05));
end
writetable(E, 'ukbb_bmi_sensitivity_edgewise.csv'); writetable(N, 'ukbb_bmi_sensitivity_network.csv');
disp(N(ismember(N.network_pair, ["SCN-SMN","SCN-VSN","SCN-CCN","CCN-DMN"]), :));
disp('done UKBB BMI sensitivity');

function [b, se, p] = ols_group(Y, X)
    n = size(X,1); dof = n - size(X,2); XtXi = inv(X'*X);
    B = XtXi * (X' * Y); R = Y - X*B; s2 = sum(R.^2,1) / dof;
    b = B(2,:)'; se = sqrt(s2 * XtXi(2,2))'; p = 2*(1 - tcdf(abs(b./se), dof));
end
function p = ols_group_p(Y, X), [~,~,p] = ols_group(Y, X); end
function q = bh(p)
    n = numel(p); [ps, i] = sort(p(:)); q = ps .* n ./ (1:n)';
    q = min(1, cummin(q(end:-1:1))); q = q(end:-1:1); out = zeros(n,1); out(i) = q; q = out;
end
