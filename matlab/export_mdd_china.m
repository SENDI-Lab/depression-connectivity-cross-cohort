% export_mdd_china.m -- export MDD-China demographics and sFNC to CSV (for permutation tests in Python)
c = {'./data/MDD_cohort/MDD_China.mat','./Downloads/MDD/MDD_China.mat'};
M = load(c{find(cellfun(@isfile,c),1)});
writetable(M.demo, './mdd_china_demo.csv');
writematrix(M.sFNC, './mdd_china_sfnc.csv');
disp('done exporting MDD-China');
