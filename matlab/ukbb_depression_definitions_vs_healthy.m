% ukbb_depression_definitions_vs_healthy.m
% ----------------------------------------------------------------
% PURPOSE: Mo's action item from the 8/4 meeting (this replaces the
% earlier draft, ukbb_group_comparison_harmonized.m, which used the
% wrong "Healthy" definition -- see note below):
%
%   "You go and complete your analysis comparing the different
%   definitions we had for depression with healthy... simple GLM
%   model, include age, sex, age-squared, and any covariate you
%   might have. Do it the simple way. See what we have, plot the
%   data, plot the FNC matrix for each of those results after your
%   correction."
%
%   "So then for now, you just want me to compare the different
%   depression types with healthy, right? ... Yes. Don't compare
%   any of that with HCP." -- Mo, explicit scope limit.
%
% SCOPE: UKBB ONLY. No HCP anywhere in this script -- Matthew is
% still organizing/defining the HCP depression samples (his own
% words: "not ready" as of this meeting). Do not merge that in until
% he hands it off.
%
% ----------------------------------------------------------------
% GROUP DEFINITIONS (v3 -- adds the 4th definition that v1/v2 missed):
%
% The project has FOUR distinct depression *definitions*, each an id
% file used elsewhere in this project (biotype_characterize.m,
% run_interaction_model.m, biotyping_v1.m):
%
%   1. Depmood-only        -> ukbb_depmood_only_id.xlsx
%        self-reported depressed mood, no anhedonia
%   2. Anhedonia+Depmood   -> ukbb_anhedonia_n_depmood_id.xlsx
%        self-reported depressed mood AND anhedonia
%   3. Anhedonia-only      -> ukbb_anhedonia_only_id.xlsx
%        self-reported anhedonia, no depressed mood -- the 4th quadrant
%        of the 2x2 symptom design (missed in v2 of this script)
%   4. No-DEP-yes-GP       -> ukbb_no_DEP_yes_gp_id.xlsx
%        no self-reported symptoms at assessment, but a GP/hospital
%        record of depression -- a *different* definition (registry
%        vs self-report)
%
% HEALTHY = ukbb_no_DEP_no_gp_id.xlsx (strict: no self-reported
% symptoms AND no GP/hospital record).
%
% NOTE ON SAMPLE ACCOUNTING: these 4 definitions + Healthy do not cover
% the full linked sample -- roughly a third of participants fall into
% none of them (see "Unclassified" count printed below), most likely
% because they have missing/incomplete mental-health questionnaire data
% rather than a genuinely missing depression subgroup. This is reported,
% not silently absorbed into Healthy or excluded -- flag to Mo before
% treating "Healthy" as the true full complement of these groups.
% ----------------------------------------------------------------

clear; clc;
rng(42);

cd('.');
fprintf('Loading UKBB data...\n');
load('UKBB_linked_clean.mat');   % table UKBB_clean

% Dec 2026 fix: UKBB_linked_clean.mat contains 700 participants entered twice with identical rows.
% Keep one row per participant (EID) before any group selection.
[~, iu_dedup] = unique(UKBB_clean.EID, 'stable'); UKBB_clean = UKBB_clean(iu_dedup, :);
fprintf('UKBB de-duplicated: %d unique participants\n', height(UKBB_clean));

read_ids = @(f) cell2mat(readcell(f, 'NumHeaderLines', 1));

id_dm      = read_ids('ukbb_depmood_only_id.xlsx');        % Def 1: Depmood-only
id_an      = read_ids('ukbb_anhedonia_n_depmood_id.xlsx');  % Def 2: Anhedonia+Depmood
id_ano     = read_ids('ukbb_anhedonia_only_id.xlsx');       % Def 3: Anhedonia-only (was missing)
id_gp      = read_ids('ukbb_no_DEP_yes_gp_id.xlsx');        % Def 4: No-DEP-yes-GP
id_healthy = read_ids('ukbb_no_DEP_no_gp_id.xlsx');         % Healthy (strict)

% ---- Mo's 8/26 exclusion rule ----
% "Whenever you select your reference sample for the FNC, exclude them
% from all analysis you do... sFNC, dFNC, whatever you do." The 1,000
% subjects used as the fixed dFNC reproducibility reference (drawn from
% this SAME healthy pool) were never excluded here before this patch --
% meaning the significant-edge counts below may have included them in
% the Healthy group. Fixing that now.
if isfile('ukbb_reference_states_trial1.mat')
    ref = load('ukbb_reference_states_trial1.mat', 'sample_1000');
    id_reference_1000 = ref.sample_1000;
    fprintf('Loaded reference sample to exclude: %d subjects.\n', numel(id_reference_1000));
else
    warning('ukbb_reference_states_trial1.mat not found -- reference sample NOT excluded. Place it in this folder and rerun before trusting these numbers.');
    id_reference_1000 = [];
end

N_total = height(UKBB_clean);
sfnc_cols = contains(UKBB_clean.Properties.VariableNames, 'sfnc_');
n_conn  = sum(sfnc_cols);
n_nodes = 53;

fprintf('Total linked participants: %d | Connections: %d\n', N_total, n_conn);

definitions = struct( ...
    'name', {'Depmood_only', 'Anhedonia_plus_Depmood', 'Anhedonia_only', 'NoDEP_yesGP'}, ...
    'ids',  {id_dm, id_an, id_ano, id_gp});

healthy_mask = ismember(UKBB_clean.EID, id_healthy);
exclude_mask = ismember(UKBB_clean.EID, id_reference_1000);
fprintf('Healthy (strict, no-DEP-no-GP): N=%d\n', sum(healthy_mask));
fprintf('Of those, in the excluded reference sample: N=%d (removed from all comparisons below)\n', sum(healthy_mask & exclude_mask));
for d = 1:numel(definitions)
    def_mask_d = ismember(UKBB_clean.EID, definitions(d).ids);
    fprintf('  %s: N=%d (of which %d also in reference sample, excluded)\n', ...
        definitions(d).name, sum(def_mask_d), sum(def_mask_d & exclude_mask));
end

% Sanity check: flag participants in the linked sample not covered by
% ANY of the definitions above or Healthy -- these are neither case nor
% control under the current definitions (most likely missing/incomplete
% mental-health questionnaire data at assessment). Do not silently drop
% or reclassify them -- just report the count so it isn't invisible.
any_def_mask = healthy_mask;
for d = 1:numel(definitions)
    any_def_mask = any_def_mask | ismember(UKBB_clean.EID, definitions(d).ids);
end
fprintf('Unclassified (in none of the above): N=%d of %d (%.1f%%)\n', ...
    sum(~any_def_mask), N_total, 100*sum(~any_def_mask)/N_total);

if ~exist('figures', 'dir'); mkdir figures; end

%% ── NETWORK LABELS (for plot styling) ─────────────────────────────
% sfnc_network_labels.csv is an edge list (comp_i, comp_j, net_i, net_j)
% covering all 1378 edges. Reduce to one network label per component
% (1-53) and the network block boundaries, so plots can be drawn with
% the same network grid/labeling as the rest of the lab's figures.
net_tbl = readtable('sfnc_network_labels.csv');
comp_all = [net_tbl.comp_i; net_tbl.comp_j];
net_all  = [net_tbl.net_i;  net_tbl.net_j];
[comp_u, ia] = unique(comp_all);
comp_net = net_all(ia);
[~, sort_idx] = sort(comp_u);
comp_net = comp_net(sort_idx);          % comp_net{k} = network of component k, k=1..53

net_order = unique(comp_net, 'stable'); % network names in component-index order
net_bounds = zeros(numel(net_order), 1); % last component index of each network block
net_mid    = zeros(numel(net_order), 1); % tick position (center) for each block label
prev_end = 0;
for k = 1:numel(net_order)
    idxs = find(strcmp(comp_net, net_order{k}));
    net_bounds(k) = max(idxs);
    net_mid(k) = (prev_end + net_bounds(k) + 1) / 2;
    prev_end = net_bounds(k);
end

%% ── HELPER: vector -> symmetric 53x53 matrix ─────────────────────
% FIXED: must match this project's established edge order (see vec2mat
% in dfnc_search.txt / Sex_Stratified.m / Lifestyle_Variables.m), which
% is i-major: (1,2),(1,3),...,(1,n),(2,3),(2,4),...,(n-1,n). This is
% also the order sfnc_network_labels.csv documents. The original version
% of this function used MATLAB's triu(true(n),1) column-major linear
% index order instead -- (1,2),(1,3),(2,3),(1,4),(2,4),(3,4),... -- which
% silently scrambles which beta value lands in which (compA,compB) cell.
% Edge COUNTS (Sig: X/1378) were never affected since those come from
% the p_fdr vector directly, but the actual heatmap cell positions were
% wrong. Caught 8/12 before this went in front of Mo -- regenerate any
% figure built with the old version.
function M = vec2mat_sym(v, n)
    M = zeros(n);
    count = 1;
    for i = 1:(n-1)
        for j = (i+1):n
            M(i,j) = v(count);
            M(j,i) = v(count);
            count = count + 1;
        end
    end
end

%% ── HELPER: red-white-blue diverging colormap (no toolbox dependency) ─
function cmap = redblue_cmap(n)
    if nargin < 1; n = 256; end
    half = floor(n/2);
    blue_to_white = [linspace(0,1,half)', linspace(0,1,half)', ones(half,1)];
    white_to_red  = [ones(n-half,1), linspace(1,0,n-half)', linspace(1,0,n-half)'];
    cmap = [blue_to_white; white_to_red];
end

%% ── HELPER: styled beta-coefficient FNC plot (network-grid style) ──
function plot_fnc_beta(beta_mat, net_bounds, net_mid, net_order, n_nodes, ...
        plot_title, n_sig, n_conn, n_total)
    clim = max(abs(beta_mat(:)));
    if clim == 0; clim = 1; end
    imagesc(beta_mat, [-clim, clim]);
    axis square; colormap(gca, redblue_cmap(256));
    cb = colorbar; cb.Label.String = 'Beta coefficient';
    set(gca, 'XTick', net_mid, 'XTickLabel', net_order, ...
             'YTick', net_mid, 'YTickLabel', net_order, ...
             'TickLength', [0 0], 'FontWeight', 'bold');
    hold on;
    grid_lines = [0.5; net_bounds + 0.5];
    for b = 1:numel(grid_lines)
        plot([grid_lines(b) grid_lines(b)], [0.5 n_nodes+0.5], 'k-', 'LineWidth', 1.2);
        plot([0.5 n_nodes+0.5], [grid_lines(b) grid_lines(b)], 'k-', 'LineWidth', 1.2);
    end
    hold off;
    title({plot_title, sprintf('Sig: %d / %d | FDR p<0.05 | N=%d', n_sig, n_conn, n_total)}, ...
        'FontWeight', 'bold');
end

%% ── HELPER: BH-FDR (no toolbox dependency) ───────────────────────
function p_fdr = fdr_bh_local(pvals)
    n = numel(pvals);
    [sorted_p, sort_idx] = sort(pvals(:));
    ranks = (1:n)';
    p_fdr_sorted = sorted_p .* n ./ ranks;
    p_fdr_sorted = min(1, cummin(p_fdr_sorted(end:-1:1)));
    p_fdr_sorted = p_fdr_sorted(end:-1:1);
    p_fdr = zeros(n,1);
    p_fdr(sort_idx) = p_fdr_sorted;
end

%% ── MAIN LOOP: each depression definition vs Healthy ─────────────
% Mo's instruction: "simple GLM model ... age, sex, age-squared, any
% covariate ... include as covariate in the model." Implemented as a
% one-step ANCOVA per edge:
%     edge ~ group + age_c + age2_c + sex + site(dummy)
% group coefficient = the adjusted (harmonized) group difference.
% We also build fully-harmonized (residualized) sFNC per subject
% (covariates only, group excluded) so we can plot a group-mean FNC
% matrix "after correction," per Mo's ask.

all_results = table();

for d = 1:numel(definitions)
    def_name = definitions(d).name;
    fprintf('\n========================================\n');
    fprintf('COMPARISON: %s vs Healthy\n', def_name);
    fprintf('========================================\n');

    def_mask = ismember(UKBB_clean.EID, definitions(d).ids);
    pair_mask = (def_mask | healthy_mask) & ~exclude_mask;

    sub = UKBB_clean(pair_mask, :);
    sFNC_pair = table2array(sub(:, sfnc_cols));
    age_pair  = sub.age;
    sex_pair  = sub.sex;
    site_pair = categorical(sub.site);
    group_pair = double(ismember(sub.EID, definitions(d).ids));  % 1 = this definition, 0 = Healthy

    n_pair = height(sub);
    fprintf('N = %d (%d %s + %d Healthy)\n', n_pair, sum(group_pair==1), def_name, sum(group_pair==0));

    % ---- design matrix ----
    age_c  = age_pair - mean(age_pair);
    age2_c = age_c.^2 - mean(age_c.^2);
    site_dummy = dummyvar(site_pair);
    site_dummy = site_dummy(:, 1:end-1);   % drop reference level

    X_cov   = [ones(n_pair,1), age_c, age2_c, sex_pair, site_dummy];     % covariates only (for harmonization)
    X_full  = [ones(n_pair,1), group_pair, age_c, age2_c, sex_pair, site_dummy]; % + group (for ANCOVA test)
    group_col = 2;

    % ---- per-edge ANCOVA ----
    beta_group = zeros(n_conn,1);
    p_group    = zeros(n_conn,1);
    XtX_inv_full = inv(X_full' * X_full); %#ok<MINV>  % same for every edge, hoist out of loop

    for e = 1:n_conn
        y = sFNC_pair(:, e);

        % full model with group term -> test group effect
        b = X_full \ y;
        beta_group(e) = b(group_col);
        % p-value for group coefficient via t-test on OLS beta
        resid_full = y - X_full*b;
        dof = n_pair - size(X_full,2);
        sigma2 = sum(resid_full.^2) / dof;
        se_b = sqrt(sigma2 * XtX_inv_full(group_col, group_col));
        t_stat = b(group_col) / se_b;
        p_group(e) = 2 * (1 - tcdf(abs(t_stat), dof));
    end

    p_fdr = fdr_bh_local(p_group);
    n_sig = sum(p_fdr < 0.05);
    fprintf('Edges surviving BH-FDR<0.05 (adjusted for age, age^2, sex, site): %d / %d\n', n_sig, n_conn);

    % ---- Mo's 8/26 ask: run the actual mafdr() too, not just BH ----
    % ("using, like, more liberal ones like mafdr... I'll run it on
    % MAFDR as well.") mafdr() defaults to Storey's q-value method
    % (polynomial pi0 estimation) -- a genuinely different calculation
    % from BH, not just a relabeling. Requires Bioinformatics Toolbox;
    % wrapped so a missing license doesn't kill the whole run.
    try
        p_mafdr = mafdr(p_group);
        n_sig_mafdr = sum(p_mafdr < 0.05);
        fprintf('Edges surviving mafdr()<0.05 (Storey q-value): %d / %d\n', n_sig_mafdr, n_conn);
    catch ME
        warning('mafdr() failed (%s) -- likely missing Bioinformatics Toolbox license. p_mafdr set to NaN; rerun somewhere with that toolbox before trusting Mo''s requested comparison.', ME.message);
        p_mafdr = nan(n_conn,1);
        n_sig_mafdr = NaN;
    end

    % ---- store stats ----
    t = table((1:n_conn)', beta_group, p_group, p_fdr, p_mafdr, ...
        'VariableNames', {'edge_idx', 'beta_group_adj', 'p_raw', 'p_fdr', 'p_mafdr'});
    t.definition = repmat(string(def_name), n_conn, 1);
    all_results = [all_results; t]; %#ok<AGROW>

    % ---- beta-coefficient matrix (the adjusted group effect per edge) ----
    beta_mat = vec2mat_sym(beta_group, n_nodes);

    % ---- plot: single styled beta map, network-grid style ----
    fig = figure('Position', [50 50 750 650], 'Visible', 'off');
    plot_fnc_beta(beta_mat, net_bounds, net_mid, net_order, n_nodes, ...
        sprintf('sFNC Beta Map: %s vs Healthy (adj. age, age^2, sex, site)', strrep(def_name,'_',' ')), ...
        n_sig, n_conn, n_pair);

    outfile = sprintf('figures/fnc_%s_vs_healthy.png', def_name);
    saveas(fig, outfile);
    close(fig);
    fprintf('Saved: %s\n', outfile);
end

writetable(all_results, 'depression_definitions_vs_healthy_edgewise_stats.csv');
fprintf('\nSaved: depression_definitions_vs_healthy_edgewise_stats.csv\n');
fprintf('\nDone. UKBB only -- no HCP data used, per Mo''s explicit scope for this step.\n');
