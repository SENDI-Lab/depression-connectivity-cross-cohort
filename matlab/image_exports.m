% Export 1: Depression group betas + significance (you already have this)
% depression_betas_export.csv -- already done

% Export 2: Network labels for each of the 1378 connections
% This maps each sFNC index to its two network names

load('UKBB_lifestyle_clean.mat'); % or whatever your main data file is called

% Network names from NeuroMark 53-component parcellation
% FIXED Oct 2026: the original hand-typed list had wrong network sizes
% (4/3/6/5/7/8/20). Standard NeuroMark 53 order, matching
% sFNC_GLM_analysis.m: SC 1-5, AD 6-7, SM 8-16, VS 17-25, CC 26-42,
% DM 43-49, CB 50-53.
netNames = [repmat({'SCN'},1,5), repmat({'ADN'},1,2), repmat({'SMN'},1,9), ...
            repmat({'VSN'},1,9), repmat({'CCN'},1,17), repmat({'DMN'},1,7), ...
            repmat({'CBN'},1,4)];

% Build connection label table
idx = 1;
conn_i = zeros(1378,1);
conn_j = zeros(1378,1);
net_i  = cell(1378,1);
net_j  = cell(1378,1);

for i = 1:53
    for j = i+1:53
        conn_i(idx) = i;
        conn_j(idx) = j;
        net_i{idx}  = netNames{i};
        net_j{idx}  = netNames{j};
        idx = idx + 1;
    end
end

T = table(conn_i, conn_j, net_i, net_j, ...
    'VariableNames', {'comp_i','comp_j','net_i','net_j'});
writetable(T, 'sfnc_network_labels.csv');
fprintf('Saved sfnc_network_labels.csv\n');