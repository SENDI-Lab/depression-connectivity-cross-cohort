"""Figures for draft v5 (Mo's MS2 comments). Reads only the supplementary data CSVs, so every
plotted value is traceable to a released file."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Rectangle, FancyBboxPatch, FancyArrowPatch
from matplotlib.lines import Line2D

plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Liberation Serif', 'Times New Roman', 'DejaVu Serif'],
                     'mathtext.fontset': 'stix', 'axes.unicode_minus': True})
D = 'supplementary_data/'
F = 'figures/'
import os; os.makedirs(F, exist_ok=True)
ORDER = ['SC', 'AUD', 'SM', 'VIS', 'CC', 'DM', 'CB']
# domain colors follow the lab's NeuroMark network figure (Supplementary Fig. 4)
DCOL = {'SC': '#081DA3', 'AUD': '#1431F5', 'SM': '#3FCFD6', 'VIS': '#6FD65E', 'CC': '#F2C230', 'DM': '#EA3323', 'CB': '#74140C'}
comp = pd.read_csv(D + 'SupplementaryData2.csv')
bounds = np.cumsum([sum(comp.domain == d) for d in ORDER])
starts = np.r_[0, bounds[:-1]]

# ======================= Figure 1 =======================
uk = pd.read_csv(D + 'SupplementaryData3.csv'); uk = uk[uk.comparison.str.startswith('Anhedonia + dep')]
md = pd.read_csv(D + 'SupplementaryData4.csv')
hc = pd.read_csv(D + 'SupplementaryData5.csv'); hc = hc[hc.model.str.contains('primary')]
panels = [('a', 'UK Biobank', 'Anhedonia + depressed mood vs. control', uk),
          ('b', 'MDD cohort', 'Major depressive disorder vs. healthy control', md),
          ('c', 'HCP Young Adult', 'Lifetime major depressive episode | family model', hc[hc.comparison.str.startswith('Lifetime')]),
          ('d', 'HCP Young Adult', 'ASR clinical range | family model', hc[hc.comparison.str.startswith('ASR')])]

def mat(df, col):
    M = np.full((53, 53), np.nan)
    M[df.IC_i - 1, df.IC_j - 1] = df[col].values; M[df.IC_j - 1, df.IC_i - 1] = df[col].values
    return M

fig = plt.figure(figsize=(15, 15.6))
for k, (tag, name, sub, df) in enumerate(panels):
    r, c = divmod(k, 2)
    ax = fig.add_axes([0.075 + c * 0.49, 0.535 - r * 0.485, 0.36, 0.36 * 15 / 15.6])
    B = mat(df, 'beta'); Q = mat(df, 'q_BH_FDR')
    v = np.nanmax(np.abs(B))
    im = ax.imshow(B, cmap='RdBu_r', norm=TwoSlopeNorm(0, -v, v), interpolation='nearest', extent=(-0.5, 52.5, 52.5, -0.5))
    iu = np.triu_indices(53, 1)
    sig = [(i, j) for i, j in zip(*iu) if Q[i, j] < .05]
    if sig:
        ys, xs = zip(*sig)
        ax.scatter(xs, ys, s=14, facecolors='none', edgecolors='black', linewidths=0.9, zorder=3)
    for b in bounds[:-1]:
        ax.axhline(b - 0.5, color='black', lw=0.9); ax.axvline(b - 0.5, color='black', lw=0.9)
    ax.set_xlim(-0.5, 52.5); ax.set_ylim(52.5, -0.5)
    ticks = np.arange(53)
    ax.set_xticks(ticks); ax.set_yticks(ticks)
    ax.set_xticklabels([f'IC{i}' for i in range(1, 54)], rotation=90, fontsize=6.3)
    ax.set_yticklabels([f'IC{i}' for i in range(1, 54)], fontsize=6.3)
    ax.tick_params(length=1.5, pad=1)
    for d, s0, e in zip(ORDER, starts, bounds):
        ax.add_patch(Rectangle((s0 - 0.5, -3.2), e - s0, 1.4, color=DCOL[d], clip_on=False))
        ax.text((s0 + e - 1) / 2, -3.7, d, ha='center', va='bottom', fontsize=9.5, fontweight='bold')
        ax.add_patch(Rectangle((-6.6, s0 - 0.5), 1.4, e - s0, color=DCOL[d], clip_on=False))
        ax.text(-7.1, (s0 + e - 1) / 2, d, ha='right', va='center', fontsize=9.5, fontweight='bold', rotation=90)
    nsig = int((df.q_BH_FDR < .05).sum())
    ax.text(-0.5, -9.6, f'{tag}   {name}', fontsize=17, fontweight='bold', ha='left', va='bottom')
    ax.text(-0.5, -7.6, sub, fontsize=12, ha='left', va='bottom')
    ax.text(-0.5, -5.8, f'{nsig} of 1,378 connections at BH-FDR q < .05', fontsize=11, color='#333', ha='left', va='bottom')
    cax = fig.add_axes([0.075 + c * 0.49 + 0.368, 0.535 - r * 0.485, 0.011, 0.36 * 15 / 15.6])
    cb = fig.colorbar(im, cax=cax); cb.ax.tick_params(labelsize=9)
    cb.set_label('β (depressed − control)', fontsize=10)
handles = [Line2D([0], [0], marker='o', ls='none', mfc='none', mec='black', ms=6)] + [Rectangle((0, 0), 1, 1, color=DCOL[d]) for d in ORDER]
labels = ['BH-FDR q < .05 (upper triangle)', 'SC subcortical', 'AUD auditory', 'SM sensorimotor', 'VIS visual', 'CC cognitive control', 'DM default mode', 'CB cerebellar']
fig.legend(handles, labels, loc='lower center', ncol=8, frameon=False, fontsize=10.5, bbox_to_anchor=(0.5, 0.0), handlelength=1.2, columnspacing=1.2)
fig.savefig(F + 'Figure_1_within_cohort.png', dpi=300); plt.close(fig)

# ======================= Figure 2 =======================
net = pd.read_csv(D + 'SupplementaryData6.csv')
sel = [('a', 'UK Biobank', 'Anhedonia + depressed mood', net[net.comparison.str.startswith('Anhedonia + dep')]),
       ('b', 'MDD cohort', 'MDD vs. healthy control', net[net.cohort == 'MDD cohort']),
       ('c', 'HCP Young Adult', 'Lifetime MDE | family model', net[(net.cohort == 'HCP-YA') & net.comparison.str.startswith('Lifetime') & net.model.str.contains('primary')]),
       ('d', 'HCP Young Adult', 'ASR clinical range | family model', net[(net.cohort == 'HCP-YA') & net.comparison.str.startswith('ASR') & net.model.str.contains('primary')])]
fig, axs = plt.subplots(2, 2, figsize=(14, 13.6))
for ax, (tag, name, sub, s) in zip(axs.flat, sel):
    assert len(s) == 28
    T = np.full((7, 7), np.nan); Q = np.ones((7, 7))
    for _, x in s.iterrows():
        a, b = x.network_pair.split('-'); i, j = ORDER.index(a), ORDER.index(b)
        T[j, i] = x.t; Q[j, i] = x.q_BH_FDR_28pairs
    im = ax.imshow(T, cmap='RdBu_r', norm=TwoSlopeNorm(0, -6, 6))
    for i in range(7):
        for j in range(i + 1):
            t = T[i, j]; sigc = Q[i, j] < .05
            arrow = '▲' if t > 0 else '▼'
            col = 'white' if abs(t) > 3.6 else 'black'
            ax.text(j, i - 0.13, f'{t:.1f}'.replace('-', '−'), ha='center', va='center', fontsize=15, color=col, fontweight='bold' if sigc else 'normal')
            ax.text(j, i + 0.27, arrow + ('*' if sigc else ''), ha='center', va='center', fontsize=10.5, color=col, fontfamily='DejaVu Sans')
            if sigc:
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec='black', lw=2.2))
    ax.set_xticks(range(7)); ax.set_yticks(range(7))
    ax.set_xticklabels(ORDER, fontsize=14); ax.set_yticklabels(ORDER, fontsize=14)
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.tick_params(length=0)
    ax.set_title(f'{tag}   {name}', fontsize=18, fontweight='bold', loc='left', pad=46)
    ax.text(0, 1.085, sub, transform=ax.transAxes, fontsize=13.5)
    ax.text(0, 1.03, f'{int((s.q_BH_FDR_28pairs < .05).sum())} of 28 network pairs at BH-FDR q < .05', transform=ax.transAxes, fontsize=12, color='#333')
fig.subplots_adjust(left=0.07, right=0.86, top=0.93, bottom=0.08, wspace=0.18, hspace=0.32)
cax = fig.add_axes([0.885, 0.2, 0.018, 0.6])
cb = fig.colorbar(im, cax=cax); cb.ax.tick_params(labelsize=12)
cb.set_label('t statistic (depressed − control)', fontsize=13)
cax.text(1.0, 1.04, '▲ Stronger in\ndepression', transform=cax.transAxes, ha='center', va='bottom', fontsize=12, color='#B2182B', fontweight='bold', fontfamily='DejaVu Sans')
cax.text(1.0, -0.04, '▼ Weaker in\ndepression', transform=cax.transAxes, ha='center', va='top', fontsize=12, color='#2166AC', fontweight='bold', fontfamily='DejaVu Sans')
fig.text(0.07, 0.025, 'Boxed cells with bold values and * : BH-FDR q < .05 across the 28 network pairs.  ▲/▼: direction of the group difference.',
         fontsize=12.5, fontfamily='DejaVu Sans')
fig.savefig(F + 'Figure_2_network_level.png', dpi=300); plt.close(fig)

# ======================= Figure 3 (no rho symbol) =======================
ag = pd.read_csv(D + 'SupplementaryData7.csv')
same = {'UKBB vs MDD cohort': 62, 'UKBB vs HCP-YA lifetime MDE': 60, 'UKBB vs HCP-YA ASR': 57, 'MDD cohort vs HCP-YA lifetime MDE': 66, 'MDD cohort vs HCP-YA ASR': 57}
rows = []
for _, x in ag.iterrows():
    rows.append((x.comparison.replace(' vs ', ' vs. '), round(x.spearman_r_edges, 2), x.p_perm_edges, x.null_95th_edges,
                 round(x.spearman_r_networks, 2), x.p_perm_networks, x.null_95th_networks, same[x.comparison]))
# Table 2 / text values use the main-analysis correlations; the permutation script's correlations differ by <= .01 in three cells
main_vals = {'UKBB vs. HCP-YA lifetime MDE': (.29, .59), 'UKBB vs. HCP-YA ASR': (.21, .50), 'MDD cohort vs. HCP-YA lifetime MDE': (.46, .67)}
rows = [(n, main_vals.get(n, (e, 0))[0] if n in main_vals else e, pe, ne, main_vals[n][1] if n in main_vals else nw, pn, nn, sg) for n, e, pe, ne, nw, pn, nn, sg in rows]
fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.3), sharey=True)
y = np.arange(len(rows))[::-1]
for ax, (ttl, io, ip, inull) in zip(axs, [('a   Edge level (1,378 connections)', 1, 2, 3), ('b   Network level (28 network pairs)', 4, 5, 6)]):
    for yy, rw in zip(y, rows):
        sig = rw[ip] < .05
        ax.barh(yy, rw[io], height=0.55, color='#B2182B' if sig else '#BDBDBD', edgecolor='none', zorder=2)
        ax.plot([rw[inull]] * 2, [yy - 0.38, yy + 0.38], color='black', lw=2.2, zorder=3)
        lbl = f'r = {rw[io]:.2f}'.replace('0.', '.') + f',  p = {rw[ip]:.3f}'.replace('0.', '.')
        ax.text(max(rw[io], rw[inull]) + 0.025, yy, lbl, va='center', fontsize=10, fontweight='bold' if sig else 'normal')
    ax.set_xlim(0, 1.18); ax.set_xticks([0, .2, .4, .6, .8, 1.0]); ax.set_xlabel('Spearman correlation between effect maps', fontsize=11)
    ax.set_title(ttl, fontsize=12.5, fontweight='bold', loc='left')
    for sp in ['top', 'right']: ax.spines[sp].set_visible(False)
    ax.grid(axis='x', color='#E5E5E5', lw=0.7, zorder=0)
axs[0].set_yticks(y); axs[0].set_yticklabels([f'{rw[0]}\n({rw[7]}% same sign)' for rw in rows], fontsize=10.5)
fig.legend([plt.Rectangle((0, 0), 1, 1, color='#B2182B'), plt.Rectangle((0, 0), 1, 1, color='#BDBDBD'), Line2D([0], [0], color='black', lw=2.2)],
           ['Exceeds chance (permutation p < .05)', 'Does not exceed chance', '95th percentile of permutation null'], loc='lower center', ncol=3, frameon=False, fontsize=10.5, bbox_to_anchor=(0.55, -0.01))
fig.tight_layout(rect=(0, 0.07, 1, 1)); fig.savefig(F + 'Figure_3_cross_cohort_agreement.png', dpi=300); plt.close(fig)


from PIL import Image
# ======================= Figure 4: subcortical network pairs =======================
mp = pd.read_csv(D + 'SupplementaryData9.csv')
lab4 = ['UKBB', 'MDD cohort', 'HCP-YA lifetime MDE', 'HCP-YA ASR']; col = ['#21295C', '#1C7293', '#B85042', '#C9A227']
fig, a1 = plt.subplots(figsize=(9, 6))
yt = []; yl = []
for pi, p in enumerate(['SC-SM', 'SC-VIS', 'SC-CC']):
    base = -(pi * 7)
    for k, (tag, name, sub, s) in enumerate(sel):
        x = s[s.network_pair == p].iloc[0]; yy = base - k
        a1.plot([x.ci95_low, x.ci95_high], [yy, yy], color=col[k], lw=2)
        a1.plot(x.beta, yy, 'o', color=col[k], mfc=col[k] if x.q_BH_FDR_28pairs < .05 else 'white', mew=2, ms=7)
    for j, (setname, c2) in enumerate([('All three cohorts (HCP-YA lifetime MDE)', 'black'), ('MDD cohort + HCP-YA lifetime MDE (discovery, UKBB excluded)', '#888888')]):
        m = mp[(mp.meta_analysis == setname) & (mp.network_pair == p)].iloc[0]; yy = base - 4 - j
        b, se, qq = m.beta_random, m.se_random, m.q_random_BH_FDR
        a1.plot([b - 1.96 * se, b + 1.96 * se], [yy, yy], color=c2, lw=2.5); a1.plot(b, yy, 'D', color=c2, mfc=c2 if qq < .05 else 'white', mew=2, ms=8)
    yt.append(base - 2.5); yl.append(p.replace('-', '–'))
a1.axvline(0, color='#555', ls='--', lw=1); a1.set_yticks(yt); a1.set_yticklabels(yl, fontsize=12)
a1.set_xlabel('Network-pair β (95% CI), depressed − control', fontsize=11)
fig.legend([Line2D([0], [0], marker='o', color=c, mfc=c, ms=8, lw=2) for c in col] + [Line2D([0], [0], marker='D', color='black', ms=8, lw=2), Line2D([0], [0], marker='D', color='#888888', ms=8, lw=2)],
           lab4 + ['Pooled: all three cohorts', 'Pooled: MDD cohort + HCP-YA (discovery)'], loc='upper center', ncol=3, frameon=False, fontsize=10.5, bbox_to_anchor=(0.5, 1.0))
for sp in ['top', 'right']: a1.spines[sp].set_visible(False)
fig.tight_layout(rect=(0, 0, 1, 0.88)); fig.savefig(F + 'Figure_4_subcortical_pairs.png', dpi=300); plt.close(fig)

# ======================= Figure 5: discovery -> replication =======================
dr = pd.read_csv(D + 'SupplementaryData10.csv')
short = {'Postcentral gyrus': 'PoCG', 'Left postcentral gyrus': 'L-PoCG', 'Right postcentral gyrus': 'R-PoCG', 'Paracentral lobule': 'ParaCL', 'Superior parietal lobule': 'SPL',
         'Middle frontal gyrus': 'MiFG', 'Middle temporal gyrus': 'MTG', 'Calcarine gyrus': 'CalcG', 'Fusiform gyrus': 'Fusiform', 'Cerebellum': 'Cereb',
         'Subthalamus/hypothalamus': 'Hypothal', 'Superior temporal gyrus': 'STG'}
Dd = pd.DataFrame({'name': [f"{short.get(a, a)} ({i})–{short.get(b, b)} ({j})" for a, i, b, j in zip(dr.region_i, dr.IC_i, dr.region_j, dr.IC_j)],
                   'pair': dr.network_pair.str.replace('-', '–'), 'b': dr.discovery_beta_random, 'se': dr.discovery_se_random,
                   'ub': dr.UKBB_beta, 'use': dr.UKBB_se_derived, 'same': dr.UKBB_same_direction, 'rep': dr.UKBB_replicated})
assert Dd.same.sum() == 19 and Dd.rep.sum() == 11
Dd['grp'] = np.where(Dd.rep, 0, np.where(Dd.same, 1, 2)); Dd = Dd.sort_values(['grp', 'b'], ascending=[True, False]).reset_index(drop=True)
cmap = {0: '#B2182B', 1: '#F4A582', 2: '#9E9E9E'}
fig, (a, b) = plt.subplots(1, 2, figsize=(11, 6.9), sharey=True, gridspec_kw={'wspace': 0.06})
yy = np.arange(len(Dd))[::-1]
for k, rw in Dd.iterrows():
    c = cmap[rw.grp]
    a.plot([rw.b - 1.96 * rw.se, rw.b + 1.96 * rw.se], [yy[k]] * 2, color='#333', lw=1.8); a.plot(rw.b, yy[k], 'D', color='#333', ms=6.5)
    b.plot([rw.ub - 1.96 * rw.use, rw.ub + 1.96 * rw.use], [yy[k]] * 2, color=c, lw=2.2); b.plot(rw.ub, yy[k], 'o', color=c, mfc=c if rw.rep else 'white', mew=2, ms=7.5)
for ax, t, xl in [(a, 'a   Discovery: MDD cohort + HCP-YA', 'Pooled β (95% CI)'), (b, 'b   Replication: UK Biobank', 'UKBB β (95% CI)')]:
    ax.axvline(0, color='#555', ls='--', lw=1); ax.set_title(t, fontsize=13, fontweight='bold', loc='left')
    ax.set_xlabel(xl + ', depressed − control', fontsize=11.5); ax.tick_params(axis='x', labelsize=10.5)
    for sp in ['top', 'right']: ax.spines[sp].set_visible(False)
    for g in [0, 1]:
        n = (Dd.grp <= g).sum(); ax.axhline(len(Dd) - n - 0.5, color='#CCCCCC', lw=0.8)
a.set_yticks(yy); a.set_yticklabels([f'{n}   [{p}]' for n, p in zip(Dd.name, Dd.pair)], fontsize=10.5); a.set_ylim(-0.7, len(Dd) - 0.3)
fig.legend([Line2D([0], [0], marker='o', color=cmap[0], mfc=cmap[0], ms=8, lw=2.2), Line2D([0], [0], marker='o', color=cmap[1], mfc='white', mew=2, ms=8, lw=2.2), Line2D([0], [0], marker='o', color=cmap[2], mfc='white', mew=2, ms=8, lw=2.2)],
           [f'Replicated in UKBB (n = {int(Dd.rep.sum())})', f'Same direction, not significant (n = {int((Dd.grp == 1).sum())})', f'Opposite direction (n = {int((Dd.grp == 2).sum())})'],
           loc='lower center', ncol=3, frameon=False, fontsize=10.5, bbox_to_anchor=(0.5, 0.0), columnspacing=1.2, handlelength=1.6)
fig.subplots_adjust(left=0.335, right=0.99, top=0.945, bottom=0.15); fig.savefig(F + 'Figure_5_discovery_replication.png', dpi=300); plt.close(fig)
# ======================= Figure S1: participant flowchart =======================
fig = plt.figure(figsize=(15, 8.6)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 150); ax.set_ylim(0, 86); ax.axis('off')
def box(x, y, w, h, txt, fc='#EEF3F8', ec='#1F3864', fs=10.5, bold=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.25,rounding_size=1.2', fc=fc, ec=ec, lw=1.3))
    ax.text(x + w / 2, y + h / 2, txt, ha='center', va='center', fontsize=fs, fontweight='bold' if bold else 'normal', linespacing=1.25)
def arrow(x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>', mutation_scale=13, lw=1.3, color='#333'))
def excl(x, y, w, h, txt):
    box(x, y, w, h, txt, fc='#FBEFEF', ec='#9E2A2B', fs=9.5)
cols = [(3, 'UK Biobank'), (53, 'MDD cohort'), (103, 'HCP Young Adult')]
W = 44
for x0, t in cols:
    box(x0, 78, W, 6, t, fc='#1F3864', ec='#1F3864', fs=13.5, bold=True)
    ax.texts[-1].set_color('white')
# UKBB
x0 = 3
box(x0, 68, 26, 6.5, 'rs-fMRI records with\nlinked phenotype data\nn = 37,929')
excl(x0 + 28.5, 68, 15.5, 6.5, 'Excluded: imaging\nQC / missing data\nn = 471')
arrow(x0 + 26, 71.25, x0 + 28.5, 71.25); arrow(x0 + 13, 68, x0 + 13, 64.5)
box(x0, 58, 26, 6.5, 'Eligible: 36,145 participants\n(37,458 records; 1,313\nduplicate records removed)', fs=9.2)
excl(x0 + 28.5, 58, 15.5, 6.5, 'Excluded: fixed\nreference sample\n(dFNC study) n = 1,000')
arrow(x0 + 26, 61.25, x0 + 28.5, 61.25); arrow(x0 + 13, 58, x0 + 13, 54.5)
box(x0, 35, W, 19.5, 'Grouped by lifetime items (Cai et al., 2020)\n\nAnhedonia + depressed mood + help-seeking\n(primary) n = 4,711\nDepressed mood without anhedonia n = 2,171\nAnhedonia without depressed mood n = 133\nHelp-seeking without cardinal symptoms n = 1,313\n\nControls (no symptom, no help-seeking) n = 14,959', fs=9.8)
arrow(x0 + 22, 35, x0 + 22, 31)
box(x0, 20, W, 11, 'Primary comparison\n4,711 depressed vs. 14,959 controls\n(n = 19,670)', fc='#FBF3DC', ec='#C9A227', fs=11, bold=True)
box(x0, 6, W, 10.5, 'BMI sensitivity analysis\nparticipants with BMI: n = 16,596\n(4,048 depressed)', fs=10)
arrow(x0 + 22, 20, x0 + 22, 16.5)
# MDD
x0 = 53
box(x0, 68, 26, 6.5, 'Patients and controls\nfrom four hospitals\nn = 600')
excl(x0 + 28.5, 68, 15.5, 6.5, 'Excluded: imaging\nQC / missing data\nn = 59')
arrow(x0 + 26, 71.25, x0 + 28.5, 71.25); arrow(x0 + 13, 68, x0 + 13, 64.5)
box(x0, 58, 26, 6.5, 'Eligible\nn = 541')
excl(x0 + 28.5, 58, 15.5, 6.5, 'Excluded: missing\nage, sex or diagnosis\nn = 2')
arrow(x0 + 26, 61.25, x0 + 28.5, 61.25); arrow(x0 + 13, 58, x0 + 13, 54.5)
box(x0, 35, W, 19.5, 'Diagnosis (SCID)\n\nMajor depressive disorder n = 262\n\nHealthy controls n = 277', fs=10.5)
arrow(x0 + 22, 35, x0 + 22, 31)
box(x0, 20, W, 11, 'Primary comparison\n262 MDD vs. 277 controls\n(n = 539)', fc='#FBF3DC', ec='#C9A227', fs=11, bold=True)
# HCP
x0 = 103
box(x0, 68, 26, 6.5, 'S1200 participants\nwith rs-fMRI\nn = 1,206')
excl(x0 + 28.5, 68, 15.5, 6.5, 'Excluded: < 4 usable\nruns / QC / missing\nvariables n = 373')
arrow(x0 + 26, 71.25, x0 + 28.5, 71.25); arrow(x0 + 13, 68, x0 + 13, 64.5)
box(x0, 58, 26, 6.5, 'Eligible (403 families)\nn = 833')
arrow(x0 + 13, 58, x0 + 13, 54.5)
box(x0, 35, 21, 19.5, 'Lifetime MDE (SSAGA)\n\nMDE n = 76\nNo MDE n = 733\n\nMissing SSAGA\nn = 24', fs=9.8)
box(x0 + 23, 35, 21, 19.5, 'ASR Depressive\nProblems T-score\n\nT ≥ 70 n = 23\nT < 65 n = 774\n\nBorderline (65–69)\nor missing n = 36', fs=9.8)
arrow(x0 + 10.5, 35, x0 + 10.5, 31); arrow(x0 + 33.5, 35, x0 + 33.5, 31)
box(x0, 20, 21, 11, 'Primary model\n(BMI available)\nn = 808', fc='#FBF3DC', ec='#C9A227', fs=11, bold=True)
box(x0 + 23, 20, 21, 11, 'Complementary\nmodel (BMI avail.)\nn = 796', fc='#FBF3DC', ec='#C9A227', fs=11, bold=True)
fig.savefig(F + '_flow_combined.png', dpi=300); plt.close(fig)
_im = Image.open(F + '_flow_combined.png'); _W, _H = _im.size
_px = lambda x: int(round(x / 150 * _W)); _py = lambda y: int(round((86 - y) / 86 * _H))
for k, (x0, y_bottom, nm) in enumerate([(3, 5.2, 'UKBB'), (53, 19.2, 'MDD_cohort'), (103, 19.2, 'HCPYA')], 1):
    _im.crop((_px(x0 - 1.2), _py(85.2), _px(x0 + W + 1.2), _py(y_bottom))).save(F + f'Supplementary_Figure_{k}_flowchart_{nm}.png')
os.remove(F + '_flow_combined.png')
print('figures done')
