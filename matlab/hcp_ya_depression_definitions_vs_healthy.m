% hcp_ya_depression_definitions_vs_healthy.m
% ----------------------------------------------------------------
% PURPOSE: Independent replication of the UKBB depression-definitions-
% vs-Healthy sFNC analysis (see ukbb_depression_definitions_vs_healthy.m)
% in the HCP Young Adult sample Matt provided on 9/29
% (MASTERDATABASE_HCP_YA_sFNC_DepressionOnly.mat, 833 participants).
%
% SCOPE / OPEN QUESTION -- READ BEFORE TRUSTING RESULTS:
% Matt was explicit that he did NOT know which phenotype definition to
% use and retained both. This script computes BOTH so nothing here is
% a silent guess:
%   1. Lifetime MDE:      SSAGA_Depressive_Ep == 5 (MDE+) vs == 1 (MDE-)
%   2. ASR clinical range: DSM_Depr_T >= 70 (elevated) vs < 65 (below
%                          borderline) -- participants with 65<=T<70
%                          (borderline) are excluded from this comparison,
%                          per Matt's documented bands.
% Which of these (if either) is "the" replication definition Mo wants is
% an open question for the 9/30 meeting -- do not present one as final
% without his sign-off. Per Matt's email: lifetime MDE is not necessarily
% current MDD at scanning, and the ASR clinical range is "clinically
% elevated depressive symptoms," not a confirmed diagnosis -- label
% results accordingly in any writeup.
%
% RUN HANDLING: The data has 4 separate resting-state run matrices per
% participant (sFNC1_LR, sFNC1_RL, sFNC2_LR, sFNC2_R[=REST2_RL]), same
% 833 participants each, NOT 3,332 independent subjects (explicit
% warning in Matt's email). This script averages the 4 runs into one
% participant-level sFNC estimate before analysis -- the simplest
% defensible choice, but a repeated-measures model is the documented
% alternative if averaging turns out to hide something. Flag to Mo.
%
% COVARIATES: age, age^2, sex only -- no site/acquisition covariate,
% since this is single-site HCP-YA data (unlike UKBB/MDD-China's
% multi-site design). Matches Mo's original "simple GLM ... age, sex,
% age-squared" instruction from the 8/4 meeting.
% ----------------------------------------------------------------

clear; clc;
rng(42);

%% ---- LOAD ------------------------------------------------------------
% Run from the folder containing the synced OneDrive file.
fprintf('Loading MASTERDATABASE_HCP_YA_sFNC_DepressionOnly.mat...\n');
S = load('MASTERDATABASE_HCP_YA_sFNC_DepressionOnly.mat', 'MASTERDATABASE_HCP_YA_sFNC');
DB = S.MASTERDATABASE_HCP_YA_sFNC;
T = DB.Table;
N_total = height(T);
fprintf('Loaded %d participants.\n', N_total);

n_nodes = 53;
n_conn  = n_nodes*(n_nodes-1)/2;   % 1378, same NeuroMark atlas as UKBB/MDD-China

%% ---- COLLAPSE 4 RUNS INTO ONE PARTICIPANT-LEVEL ESTIMATE -------------
% Matt's naming: the 4th field is called sFNC2_R but contains REST2_RL.
fprintf('Averaging 4 runs (LR/RL x REST1/REST2) per participant...\n');
runs = cat(4, DB.sFNC1_LR, DB.sFNC1_RL, DB.sFNC2_LR, DB.sFNC2_R);  % 833 x 53 x 53 x 4
sFNC_mean_mat = mean(runs, 4, 'omitnan');                          % 833 x 53 x 53

% Vectorize upper triangle, i-major order -- MUST match this project's
% established edge order (see the "FIXED" note in
% ukbb_depression_definitions_vs_healthy.m / vec2mat_sym) so edge indices
% line up with sfnc_network_labels.csv and the UKBB/MDD-China edge lists.
sFNC_vec = zeros(N_total, n_conn);
for s = 1:N_total
    M = squeeze(sFNC_mean_mat(s,:,:));
    count = 1;
    for i = 1:(n_nodes-1)
        for j = (i+1):n_nodes
            sFNC_vec(s, count) = M(i,j);
            count = count + 1;
        end
    end
end
fprintf('Built %d x %d edge matrix from averaged runs.\n', size(sFNC_vec,1), size(sFNC_vec,2));

%% ---- NETWORK LABELS (same convention as UKBB/MDD-China scripts) ------
net_tbl = readtable('sfnc_network_labels.csv');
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

if ~exist('figures', 'dir'); mkdir figures; end

%% ---- HELPERS (same as UKBB/MDD-China scripts) ------------------------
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

function [beta_group, p_group, p_fdr, n_sig, p_mafdr, n_sig_mafdr] = run_ancova(sFNC_sub, group_sub, age_sub, sex_sub, n_conn)
    n_sub = numel(group_sub);
    age_c  = age_sub - mean(age_sub);
    age2_c = age_c.^2 - mean(age_c.^2);

    X_full = [ones(n_sub,1), group_sub, age_c, age2_c, sex_sub];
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

    try
        p_mafdr = mafdr(p_group);
        n_sig_mafdr = sum(p_mafdr < 0.05);
    catch ME
        warning('mafdr() failed (%s) -- likely missing Bioinformatics Toolbox license.', ME.message);
        p_mafdr = nan(n_conn,1);
        n_sig_mafdr = NaN;
    end
end

%% ---- DEFINITION 1: LIFETIME MDE (SSAGA_Depressive_Ep 5 vs 1) ---------
fprintf('\n========================================\n');
fprintf('DEFINITION 1: Lifetime MDE+ (Ep==5) vs Lifetime MDE- (Ep==1)\n');
fprintf('========================================\n');

mde_mask = ismember(T.SSAGA_Depressive_Ep, [1 5]);
fprintf('Excluded (missing/other Ep code): N=%d\n', sum(~mde_mask));

sub1 = T(mde_mask, :);
sFNC1 = sFNC_vec(mde_mask, :);
group1 = double(sub1.SSAGA_Depressive_Ep == 5);   % 1 = MDE+, 0 = MDE-
age1 = sub1.Age_in_Yrs;
sex1 = double(strcmpi(string(sub1.Sex), 'M'));    % adjust if Sex is coded differently -- check T.Sex values

fprintf('N = %d (%d MDE+ / %d MDE-)\n', numel(group1), sum(group1==1), sum(group1==0));
[beta_mde, p_mde, pfdr_mde, nsig_mde, pmafdr_mde, nsigmafdr_mde] = run_ancova(sFNC1, group1, age1, sex1, n_conn);
fprintf('Sig edges BH-FDR<0.05: %d / %d | mafdr()<0.05: %d / %d\n', nsig_mde, n_conn, nsigmafdr_mde, n_conn);

%% ---- DEFINITION 2: ASR CLINICAL RANGE (DSM_Depr_T >=70 vs <65) -------
fprintf('\n========================================\n');
fprintf('DEFINITION 2: ASR clinically elevated (T>=70) vs below-borderline (T<65)\n');
fprintf('========================================\n');

asr_mask = T.DSM_Depr_T >= 70 | T.DSM_Depr_T < 65;   % excludes borderline 65<=T<70
fprintf('Excluded (borderline 65<=T<70, or missing): N=%d\n', sum(~asr_mask));

sub2 = T(asr_mask, :);
sFNC2 = sFNC_vec(asr_mask, :);
group2 = double(sub2.DSM_Depr_T >= 70);   % 1 = clinically elevated, 0 = below borderline
age2 = sub2.Age_in_Yrs;
sex2 = double(strcmpi(string(sub2.Sex), 'M'));

fprintf('N = %d (%d elevated / %d below-borderline)\n', numel(group2), sum(group2==1), sum(group2==0));
[beta_asr, p_asr, pfdr_asr, nsig_asr, pmafdr_asr, nsigmafdr_asr] = run_ancova(sFNC2, group2, age2, sex2, n_conn);
fprintf('Sig edges BH-FDR<0.05: %d / %d | mafdr()<0.05: %d / %d\n', nsig_asr, n_conn, nsigmafdr_asr, n_conn);

%% ---- SAVE RESULTS ------------------------------------------------------
results_mde = table((1:n_conn)', beta_mde, p_mde, pfdr_mde, pmafdr_mde, ...
    'VariableNames', {'edge_idx','beta_group_adj','p_raw','p_fdr','p_mafdr'});
results_mde.definition = repmat("Lifetime_MDE", n_conn, 1);

results_asr = table((1:n_conn)', beta_asr, p_asr, pfdr_asr, pmafdr_asr, ...
    'VariableNames', {'edge_idx','beta_group_adj','p_raw','p_fdr','p_mafdr'});
results_asr.definition = repmat("ASR_Clinical_Range", n_conn, 1);

all_results = [results_mde; results_asr];
writetable(all_results, 'hcp_ya_depression_definitions_vs_healthy_edgewise_stats.csv');

summary_tbl = table( ...
    {'Lifetime_MDE'; 'ASR_Clinical_Range'}, ...
    [sum(group1==1); sum(group2==1)], ...
    [sum(group1==0); sum(group2==0)], ...
    [numel(group1); numel(group2)], ...
    [nsig_mde; nsig_asr], ...
    [nsigmafdr_mde; nsigmafdr_asr], ...
    [n_conn; n_conn], ...
    'VariableNames', {'Definition','N_Dep','N_Control','N_total','N_sig_BHFDR','N_sig_mafdr','N_edges'});
writetable(summary_tbl, 'hcp_ya_depression_definitions_vs_healthy_summary.csv');
disp(summary_tbl);

%% ---- PLOTS -------------------------------------------------------------
beta_mat_mde = vec2mat_sym(beta_mde, n_nodes);
fig1 = figure('Position', [50 50 750 650], 'Visible', 'off');
plot_fnc_beta(beta_mat_mde, net_bounds, net_mid, net_order, n_nodes, ...
    'sFNC Beta Map: HCP-YA Lifetime MDE+ vs MDE- (adj. age, age^2, sex)', nsig_mde, n_conn, numel(group1));
saveas(fig1, 'figures/fnc_HCPYA_LifetimeMDE.png');
close(fig1);

beta_mat_asr = vec2mat_sym(beta_asr, n_nodes);
fig2 = figure('Position', [50 50 750 650], 'Visible', 'off');
plot_fnc_beta(beta_mat_asr, net_bounds, net_mid, net_order, n_nodes, ...
    'sFNC Beta Map: HCP-YA ASR Clinical Range vs Below-Borderline (adj. age, age^2, sex)', nsig_asr, n_conn, numel(group2));
saveas(fig2, 'figures/fnc_HCPYA_ASRClinical.png');
close(fig2);

fprintf('\nSaved:\n');
fprintf('  hcp_ya_depression_definitions_vs_healthy_edgewise_stats.csv\n');
fprintf('  hcp_ya_depression_definitions_vs_healthy_summary.csv\n');
fprintf('  figures/fnc_HCPYA_LifetimeMDE.png\n');
fprintf('  figures/fnc_HCPYA_ASRClinical.png\n');
fprintf('\nDone. BOTH definitions computed -- confirm with Mo which (if either) is the intended replication definition before reporting either as final.\n');
