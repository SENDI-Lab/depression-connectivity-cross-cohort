"""Supplementary Figure 5: four exploratory connections, all values read from the released Supplementary Data."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy import stats
plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Liberation Serif', 'Times New Roman', 'DejaVu Serif'], 'axes.unicode_minus': True})
D = 'supplementary_data/'
F = 'figures/'
uk = pd.read_csv(D + 'SupplementaryData3.csv'); uk = uk[uk.comparison.str.startswith('Anhedonia + dep')].set_index(['IC_i', 'IC_j'])
md = pd.read_csv(D + 'SupplementaryData4.csv').set_index(['IC_i', 'IC_j'])
hc = pd.read_csv(D + 'SupplementaryData5.csv'); hc = hc[hc.model.str.contains('primary')]
hm = hc[hc.comparison.str.startswith('Lifetime')].set_index(['IC_i', 'IC_j']); ha = hc[hc.comparison.str.startswith('ASR')].set_index(['IC_i', 'IC_j'])
z = stats.norm.ppf(.975)
E = [('Thalamus–paracentral (5–10)', (5, 10)), ('Thalamus–R postcentral (5–11)', (5, 11)), ('Thalamus–SPL (5–12)', (5, 12)), ('Insula–precuneus (27–48)', (27, 48))]
lab = ['UKBB', 'MDD cohort', 'HCP-YA lifetime MDE', 'HCP-YA ASR']; col = ['#21295C', '#1C7293', '#B85042', '#C9A227']
fig, a2 = plt.subplots(figsize=(9, 6)); yt = []; yl = []
for ei, (n, k) in enumerate(E):
    vals = [(uk.loc[k].beta, uk.loc[k].se_derived), (md.loc[k].beta, md.loc[k].se_derived), (hm.loc[k].beta, hm.loc[k].se), (ha.loc[k].beta, ha.loc[k].se)]
    for j, (b, se) in enumerate(vals):
        l, h = b - z * se, b + z * se; y = -(ei * 5 + j)
        a2.plot([l, h], [y, y], color=col[j], lw=2); a2.plot(b, y, 'o', color=col[j], mfc=col[j] if l > 0 else 'white', mew=2, ms=7)
    yt.append(-(ei * 5 + 1.5)); yl.append(n)
a2.axvline(0, color='#555', ls='--', lw=1); a2.set_yticks(yt); a2.set_yticklabels(yl, fontsize=10)
a2.set_xlabel('Edge β (95% CI), depressed − control')
fig.legend([Line2D([0], [0], marker='o', color=c, mfc=c, ms=8, lw=2) for c in col], lab, loc='upper center', ncol=4, frameon=False, fontsize=9.5, bbox_to_anchor=(0.5, 1.0))
for sp in ['top', 'right']: a2.spines[sp].set_visible(False)
fig.tight_layout(rect=(0, 0, 1, 0.92)); fig.savefig(F + 'Supplementary_Figure_5_exploratory_edges.png', dpi=300); plt.close(fig)
print('ok')
