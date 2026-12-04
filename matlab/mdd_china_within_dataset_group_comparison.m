% mdd_china_within_dataset_group_comparison.m
% ----------------------------------------------------------------
% PURPOSE: Per 8/12 meeting with Mo, MDD data is now the TOP priority
% ("MDD data is the priority... to verify your finding with the MDD
% data"). This runs the SAME within-dataset group-comparison approach
% used on UKBB (ukbb_depression_definitions_vs_healthy.m) but on the
% MDD_China dataset's own MDD vs HC groups -- NOT a cross-dataset
% comparison (that's mdd_china_hc_comparison.m, a different, earlier
% script that compares China HC to UKBB HC/Dep profiles).
%
% Mo's age-range fix (8/12): UKBB starts ~42-44, MDD_China spans a
% wider/younger range. Solution -- run primary analysis on the FULL
% MDD_China sample (adjusting for age as usual), then a SECONDARY /
% SENSITIVITY analysis restricted to the age range that overlaps with
% UKBB, to see how much of the result holds up in that subset.
%   UKBB age range (UKBB_Table.mat):     44.6 - 82.3
%   MDD_China age range (demo.Age):      15.0 - 65.0
%   Overlap range used for sensitivity:  44.6 - 65.0
%
% DATA: ./Downloads/MDD/MDD_China.mat
%   sFNC: 541 x 1378 (same NeuroMark 53-node atlas as UKBB, confirmed
%         by matching edge count)
%   demo: 541 x 5 table -- Dx (0=HC,1=MDD), Age, Sex, Site (1-4), HamD
%   2 subjects missing Age, 2 missing Sex -> excluded (539 valid)
% ----------------------------------------------------------------

clear; clc;
rng(42);

cd('./Downloads/MDD');
fprintf('Loading MDD_China data...\n');
load('MDD_China.mat');   % demo, sFNC

n_nodes = 53;
n_conn  = size(sFNC, 2);
fprintf('sFNC: %d subjects x %d connections\n', size(sFNC,1), n_conn);

valid = ~isnan(demo.Age) & ~isnan(demo.Sex) & ~isnan(demo.Dx);
fprintf('Valid (non-missing Age/Sex/Dx): %d / %d\n', sum(valid), height(demo));

demo_v = demo(valid, :);
sFNC_v = sFNC(valid, :);

fprintf('HC: N=%d | MDD: N=%d\n', sum(demo_v.Dx==0), sum(demo_v.Dx==1));
fprintf('Age: %.1f - %.1f (mean %.1f)\n', min(demo_v.Age), max(demo_v.Age), mean(demo_v.Age));

%% ── NETWORK LABELS (same convention as UKBB scripts) ─────────────
net_tbl = readtable('./sfnc_network_labels.csv');
comp_all = [net_tbl.comp_i; net_tbl.comp_j];
net_all  = [net_tbl.net_i;  net_tbl.net_j];
[comp_u, ia] = unique(comp_all);
comp_net = net_all(ia);
[~, sort_idx] = sort(comp_u);
comp_net = comp_net(sort_idx);

net_order = unique(comp_net, 'stable');
net_bounds = zeros(numel(net_order), 1);
net_mid    = zeros(numel(net_order), 1);
prev_end = 0;
for k = 1:numel(net_order)
    idxs = find(strcmp(comp_net, net_order{k}));
    net_bounds(k) = max(idxs);
    net_mid(k) = (prev_end + net_bounds(k) + 1) / 2;
    prev_end = net_bounds(k);
end

if ~exist('./Downloads/MDD/figures', 'dir')
    mkdir('./Downloads/MDD/figures');
end

%% ── HELPERS (same as UKBB scripts, i-major edge order -- see 8/12 fix) ──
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

function cmap = redblue_cmap(n)
    if nargin < 1; n = 256; end
    half = floor(n/2);
    blue_to_white = [linspace(0,1,half)', linspace(0,1,half)', ones(half,1)];
    white_to_red  = [ones(n-half,1), linspace(1,0,n-half)', linspace(1,0,n-half)'];
    cmap = [blue_to_white; white_to_red];
end

function plot_fnc_beta(beta_mat, net_bounds, net_mid, net_order, n_nodes, plot_title, n_sig, n_conn, n_total)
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
    title({plot_title, sprintf('Sig: %d / %d | FDR p<0.05 | N=%d', n_sig, n_conn, n_total)}, 'FontWeight', 'bold');
end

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

function [beta_group, p_group, p_fdr, n_sig, p_mafdr, n_sig_mafdr] = run_ancova(sFNC_sub, group_sub, age_sub, sex_sub, site_sub, n_conn)
    n_sub = numel(group_sub);
    age_c  = age_sub - mean(age_sub);
    age2_c = age_c.^2 - mean(age_c.^2);
    site_dummy = dummyvar(categorical(site_sub));
    site_dummy = site_dummy(:, 1:end-1);

    X_full = [ones(n_sub,1), group_sub, age_c, age2_c, sex_sub, site_dummy];
    group_col = 2;
    XtX_inv_full = inv(X_full' * X_full); %#ok<MINV>

    beta_group = zeros(n_conn,1);
    p_group    = zeros(n_conn,1);
    dof = n_sub - size(X_full,2);
    for e = 1:n_conn
        y = sFNC_sub(:, e);
        b = X_full \ y;
        beta_group(e) = b(group_col);
        resid_full = y - X_full*b;
        sigma2 = sum(resid_full.^2) / dof;
        se_b = sqrt(sigma2 * XtX_inv_full(group_col, group_col));
        t_stat = b(group_col) / se_b;
        p_group(e) = 2 * (1 - tcdf(abs(t_stat), dof));
    end
    p_fdr = fdr_bh_local(p_group);
    n_sig = sum(p_fdr < 0.05);

    % ---- Mo's 8/26 ask: run the actual mafdr() too, not just BH ----
    % ("using, like, more liberal ones like mafdr... I'll run it on
    % MAFDR as well.") Requires Bioinformatics Toolbox; wrapped so a
    % missing license doesn't kill the whole run.
    try
        p_mafdr = mafdr(p_group);
        n_sig_mafdr = sum(p_mafdr < 0.05);
    catch ME
        warning('mafdr() failed (%s) -- likely missing Bioinformatics Toolbox license. p_mafdr set to NaN.', ME.message);
        p_mafdr = nan(n_conn,1);
        n_sig_mafdr = NaN;
    end
end

%% ── PRIMARY ANALYSIS: MDD vs HC, full sample ─────────────────────
fprintf('\n========================================\n');
fprintf('PRIMARY: MDD vs HC, full MDD_China sample\n');
fprintf('========================================\n');

group_full = demo_v.Dx;  % 1 = MDD, 0 = HC
[beta_full, p_full, pfdr_full, nsig_full, pmafdr_full, nsig_mafdr_full] = run_ancova(sFNC_v, group_full, demo_v.Age, demo_v.Sex, demo_v.Site, n_conn);
fprintf('N=%d (%d MDD + %d HC) | Sig edges BH-FDR<0.05: %d / %d (%.1f%%) | Sig edges mafdr()<0.05: %d / %d\n', ...
    numel(group_full), sum(group_full==1), sum(group_full==0), nsig_full, n_conn, 100*nsig_full/n_conn, nsig_mafdr_full, n_conn);

%% ── SECONDARY / SENSITIVITY ANALYSIS: age-overlap subset ─────────
fprintf('\n========================================\n');
fprintf('SENSITIVITY: MDD vs HC, age-overlap subset (44.6-65.0, matches UKBB range)\n');
fprintf('========================================\n');

age_overlap_mask = demo_v.Age >= 44.6 & demo_v.Age <= 65.0;
demo_ov = demo_v(age_overlap_mask, :);
sFNC_ov = sFNC_v(age_overlap_mask, :);
fprintf('N=%d (%d MDD + %d HC) in overlap range\n', height(demo_ov), sum(demo_ov.Dx==1), sum(demo_ov.Dx==0));

if sum(demo_ov.Dx==1) > 5 && sum(demo_ov.Dx==0) > 5
    [beta_ov, p_ov, pfdr_ov, nsig_ov, pmafdr_ov, nsig_mafdr_ov] = run_ancova(sFNC_ov, demo_ov.Dx, demo_ov.Age, demo_ov.Sex, demo_ov.Site, n_conn);
    fprintf('Sig edges BH-FDR<0.05: %d / %d (%.1f%%) | Sig edges mafdr()<0.05: %d / %d\n', nsig_ov, n_conn, 100*nsig_ov/n_conn, nsig_mafdr_ov, n_conn);
    % overlap with full-sample significant edges
    both_sig = sum(pfdr_full < 0.05 & pfdr_ov < 0.05);
    fprintf('Edges significant in BOTH full sample and overlap subset: %d\n', both_sig);
else
    fprintf('Too few subjects in one group for the overlap subset -- skipping.\n');
    beta_ov = nan(n_conn,1); p_ov = nan(n_conn,1); pfdr_ov = nan(n_conn,1); nsig_ov = NaN;
    pmafdr_ov = nan(n_conn,1); nsig_mafdr_ov = NaN;
end

%% ── SAVE RESULTS ──────────────────────────────────────────────────
results = table((1:n_conn)', beta_full, p_full, pfdr_full, pmafdr_full, beta_ov, p_ov, pfdr_ov, pmafdr_ov, ...
    'VariableNames', {'edge_idx','beta_full','p_full','pfdr_full','pmafdr_full','beta_overlap','p_overlap','pfdr_overlap','pmafdr_overlap'});
writetable(results, 'mdd_china_within_dataset_edgewise_stats.csv');

summary_tbl = table( ...
    {'Full_sample'; 'Age_overlap_44_65'}, ...
    [sum(group_full==1); sum(demo_ov.Dx==1)], ...
    [sum(group_full==0); sum(demo_ov.Dx==0)], ...
    [numel(group_full); height(demo_ov)], ...
    [nsig_full; nsig_ov], ...
    [nsig_mafdr_full; nsig_mafdr_ov], ...
    [n_conn; n_conn], ...
    'VariableNames', {'Analysis','N_MDD','N_HC','N_total','N_sig_BHFDR','N_sig_mafdr','N_edges'});
writetable(summary_tbl, 'mdd_china_within_dataset_summary.csv');
disp(summary_tbl);

%% ── PLOTS ─────────────────────────────────────────────────────────
beta_mat_full = vec2mat_sym(beta_full, n_nodes);
fig1 = figure('Position', [50 50 750 650], 'Visible', 'off');
plot_fnc_beta(beta_mat_full, net_bounds, net_mid, net_order, n_nodes, ...
    'sFNC Beta Map: MDD vs HC (MDD China, full sample)', nsig_full, n_conn, numel(group_full));
saveas(fig1, 'figures/fnc_MDDChina_MDD_vs_HC_full.png');
close(fig1);

if ~isnan(nsig_ov)
    beta_mat_ov = vec2mat_sym(beta_ov, n_nodes);
    fig2 = figure('Position', [50 50 750 650], 'Visible', 'off');
    plot_fnc_beta(beta_mat_ov, net_bounds, net_mid, net_order, n_nodes, ...
        'sFNC Beta Map: MDD vs HC (MDD China, age-overlap subset)', nsig_ov, n_conn, height(demo_ov));
    saveas(fig2, 'figures/fnc_MDDChina_MDD_vs_HC_ageoverlap.png');
    close(fig2);
end

fprintf('\nSaved:\n');
fprintf('  mdd_china_within_dataset_edgewise_stats.csv\n');
fprintf('  mdd_china_within_dataset_summary.csv\n');
fprintf('  figures/fnc_MDDChina_MDD_vs_HC_full.png\n');
fprintf('  figures/fnc_MDDChina_MDD_vs_HC_ageoverlap.png\n');
fprintf('\nDone.\n');
