% network_level_ancova_all_datasets.m
% ----------------------------------------------------------------
% PURPOSE (Matt, Oct 12 feedback): a formal network-level analysis.
% For each participant, average connectivity over ALL edges within each
% of the 28 network pairs (7 NeuroMark domains -> 21 between + 7 within),
% then run the same ANCOVA used edge-wise:
%     netpair_mean ~ group + age + age^2 + sex (+ site)
% and correct across the 28 pairs (BH-FDR) within each comparison.
%
% Uses the CORRECTED sfnc_network_labels.csv (standard NeuroMark 53:
% SC 1-5, AD 6-7, SM 8-16, VS 17-25, CC 26-42, DM 43-49, CB 50-53).
%
% Comparisons:
%   UKBB: each of the 4 depression definitions vs strict Healthy
%         (reference-sample exclusion applied, as in the edge-wise script)
%   MDD-China: MDD vs HC (full sample)
%   HCP-YA: Lifetime MDE (Ep 5 vs 1); ASR clinical (T>=70 vs T<65)
%           -- no site term (single site). Family structure NOT yet
%           modelled (twins/siblings) -- flagged, pending family IDs.
%
% Output: network_level_ancova_results.csv
% ----------------------------------------------------------------
clear; clc;
proj = '.';
cd(proj);

% ---- network-pair membership for each of the 1378 edges ----
lab = readtable('sfnc_network_labels.csv');
order = {'SCN','ADN','SMN','VSN','CCN','DMN','CBN'};
pair_name = strings(height(lab),1);
for e = 1:height(lab)
    a = lab.net_i{e}; b = lab.net_j{e};
    if find(strcmp(order,a)) > find(strcmp(order,b)); [a,b] = deal(b,a); end
    pair_name(e) = string(a) + "-" + string(b);
end
pairs = unique(pair_name, 'stable');
assert(numel(pairs) == 28, 'Expected 28 network pairs');
counts = arrayfun(@(p) sum(pair_name == p), pairs);
assert(sum(strcmp([lab.net_i; lab.net_j], 'CBN')) > 0);

results = table();

%% ================= UKBB =================
fprintf('Loading UKBB...\n');
load('UKBB_linked_clean.mat');   % UKBB_clean

% Dec 2026 fix: UKBB_linked_clean.mat contains 700 participants entered twice with identical rows.
% Keep one row per participant (EID) before any group selection.
[~, iu_dedup] = unique(UKBB_clean.EID, 'stable'); UKBB_clean = UKBB_clean(iu_dedup, :);
fprintf('UKBB de-duplicated: %d unique participants\n', height(UKBB_clean));
read_ids = @(f) cell2mat(readcell(f, 'NumHeaderLines', 1));
defs = struct('name', {'Depmood_only','Anhedonia_plus_Depmood','Anhedonia_only','NoDEP_yesGP'}, ...
    'ids', {read_ids('ukbb_depmood_only_id.xlsx'), read_ids('ukbb_anhedonia_n_depmood_id.xlsx'), ...
            read_ids('ukbb_anhedonia_only_id.xlsx'), read_ids('ukbb_no_DEP_yes_gp_id.xlsx')});
id_healthy = read_ids('ukbb_no_DEP_no_gp_id.xlsx');
ref = load('ukbb_reference_states_trial1.mat', 'sample_1000');
healthy_mask = ismember(UKBB_clean.EID, id_healthy);
exclude_mask = ismember(UKBB_clean.EID, ref.sample_1000);
sfnc_cols = contains(UKBB_clean.Properties.VariableNames, 'sfnc_');
for d = 1:numel(defs)
    def_mask = ismember(UKBB_clean.EID, defs(d).ids);
    m = (def_mask | healthy_mask) & ~exclude_mask;
    sub = UKBB_clean(m, :);
    F = table2array(sub(:, sfnc_cols));
    g = double(ismember(sub.EID, defs(d).ids));
    r = run_netpair(F, g, sub.age, sub.sex, sub.site, pair_name, pairs, counts);
    r.dataset = repmat("UKBB", height(r), 1);
    r.comparison = repmat(string(defs(d).name) + " vs Healthy", height(r), 1);
    results = [results; r]; %#ok<AGROW>
end
clear UKBB_clean

%% ================= MDD-China =================
fprintf('Loading MDD-China...\n');
cands = {'./data/MDD_cohort/MDD_China.mat', './Downloads/MDD/MDD_China.mat'};
f = cands{find(cellfun(@isfile, cands), 1)};
M = load(f);   % demo, sFNC
v = ~isnan(M.demo.Age) & ~isnan(M.demo.Sex) & ~isnan(M.demo.Dx);
r = run_netpair(M.sFNC(v,:), M.demo.Dx(v), M.demo.Age(v), M.demo.Sex(v), M.demo.Site(v), pair_name, pairs, counts);
r.dataset = repmat("MDD-China", height(r), 1);
r.comparison = repmat("MDD vs HC", height(r), 1);
results = [results; r];

%% ================= HCP-YA =================
fprintf('Loading HCP-YA...\n');
S = load('MASTERDATABASE_HCP_YA_sFNC_DepressionOnly.mat', 'MASTERDATABASE_HCP_YA_sFNC');
DB = S.MASTERDATABASE_HCP_YA_sFNC; T = DB.Table; N = height(T);
runs = cat(4, DB.sFNC1_LR, DB.sFNC1_RL, DB.sFNC2_LR, DB.sFNC2_R);
mm = mean(runs, 4, 'omitnan');
% NOTE: confirm whether matrices are stored subject-first or subject-last
if size(mm,1) == 53 && size(mm,3) == N, mm = permute(mm, [3 1 2]); end
F = zeros(N, 1378);
for s = 1:N
    A = squeeze(mm(s,:,:)); c = 1;
    for i = 1:52, for j = i+1:53, F(s,c) = A(i,j); c = c + 1; end, end
end
sex = double(strcmpi(string(T.Sex), 'M'));
mde = ismember(T.SSAGA_Depressive_Ep, [1 5]);
r = run_netpair(F(mde,:), double(T.SSAGA_Depressive_Ep(mde)==5), T.Age_in_Yrs(mde), sex(mde), [], pair_name, pairs, counts);
r.dataset = repmat("HCP-YA", height(r), 1); r.comparison = repmat("Lifetime MDE", height(r), 1);
results = [results; r];
asr = T.DSM_Depr_T >= 70 | T.DSM_Depr_T < 65;
r = run_netpair(F(asr,:), double(T.DSM_Depr_T(asr)>=70), T.Age_in_Yrs(asr), sex(asr), [], pair_name, pairs, counts);
r.dataset = repmat("HCP-YA", height(r), 1); r.comparison = repmat("ASR clinical range", height(r), 1);
results = [results; r];

results = movevars(results, {'dataset','comparison'}, 'Before', 1);
writetable(results, 'network_level_ancova_results.csv');
fprintf('\nSaved network_level_ancova_results.csv\n');
disp(results(results.p_fdr28 < 0.05, :));

%% ---------------- helpers ----------------
function r = run_netpair(F, g, age, sex, site, pair_name, pairs, counts)
    n = numel(g); P = numel(pairs);
    Y = zeros(n, P);
    for k = 1:P, Y(:,k) = mean(F(:, pair_name == pairs(k)), 2); end
    ac = age - mean(age); a2 = ac.^2 - mean(ac.^2);
    X = [ones(n,1), g(:), ac, a2, sex(:)];
    if ~isempty(site)
        sd = dummyvar(categorical(site)); X = [X, sd(:,1:end-1)];
    end
    XtXi = inv(X'*X); dof = n - size(X,2); tc = tinv(0.975, dof);
    beta = zeros(P,1); se = beta; p = beta;
    for k = 1:P
        b = X \ Y(:,k); res = Y(:,k) - X*b;
        se(k) = sqrt(sum(res.^2)/dof * XtXi(2,2)); beta(k) = b(2);
        p(k) = 2*(1 - tcdf(abs(beta(k)/se(k)), dof));
    end
    r = table(pairs(:), counts(:), repmat(sum(g==1),P,1), repmat(sum(g==0),P,1), beta, se, ...
        beta - tc*se, beta + tc*se, p, fdr_bh(p), ...
        'VariableNames', {'network_pair','n_edges','n_dep','n_control','beta','se','ci_low','ci_high','p','p_fdr28'});
end

function q = fdr_bh(p)
    n = numel(p); [ps, i] = sort(p(:)); q = ps .* n ./ (1:n)';
    q = min(1, cummin(q(end:-1:1))); q = q(end:-1:1); out = zeros(n,1); out(i) = q; q = out;
end
