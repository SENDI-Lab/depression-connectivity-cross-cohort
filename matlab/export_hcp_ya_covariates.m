% export_hcp_ya_covariates.m
% Exports the HCP-YA participant table (with Family_ID) to CSV so the
% family-structure models can be run. Row order = sFNC subject order.
S = load('./MASTERDATABASE_HCP_YA_sFNC_DepressionOnly_with_Family_ID.mat', 'MASTERDATABASE_HCP_YA_sFNC');
T = S.MASTERDATABASE_HCP_YA_sFNC.Table;
T.row = (1:height(T))';
writetable(T, './hcp_ya_covariates_with_family.csv');
disp('done exporting');
