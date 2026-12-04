#!/usr/bin/env python3
"""Main figures 1-6 and supplementary figures. Usage: env/venv/bin/python figures/make_figures.py [fig numbers...]
All numbers come from result files (recorded in figures/SOURCES_figures.md). Confirmatory, post hoc, exploratory and simulation panels carry a tag."""
import sys, subprocess, numpy as np, pandas as pd
sys.path.insert(0, 'figures'); from common import *
from matplotlib.patches import FancyBboxPatch, Patch
from matplotlib.lines import Line2D
import matplotlib.dates as mdates
R4 = 'analysis/p4/real/results'; EX = 'analysis/exploratory/results'
def ncase(xfile):
    """n (case, control) from a design file written by the effect scripts: controls are the rows with 0 in every contrast column."""
    con = np.array([float(x) for x in open(src(xfile)).readline().split(':')[1].split(',')]); X = pd.read_csv(xfile, sep='\t', comment='#').drop(columns=['sample', 'strata']).values.astype(float); case = (X[:, con != 0] != 0).any(1); return int(case.sum()), int((~case).sum())
def box(ax, x, y, w, h, text, fc='white', ec=INK2, fs=6.2, bold=False, color=INK, lw=0.7):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.004,rounding_size=0.012', fc=fc, ec=ec, lw=lw)); ax.text(x + w / 2, y + h / 2, text, ha='center', va='center', fontsize=fs, color=color, fontweight='bold' if bold else 'normal', linespacing=1.25)
def arrow(ax, x0, y0, x1, y1): ax.annotate('', xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle='-|>', color=INK2, lw=0.7, shrinkA=0, shrinkB=0, mutation_scale=7))

# =============================================================================================================== Figure 1
def fig1():
    start('Figure 1'); fig = plt.figure(figsize=(7.2, 6.1)); ax = fig.add_axes([0, 0.36, 1, 0.64]); ax.set_xlim(0, 1); ax.set_ylim(0.36, 1); ax.axis('off')
    ax.text(0, 0.985, 'a  Study design and data', fontsize=8, fontweight='bold', va='top')
    ME = 'analysis/effects'; TE = 'analysis/p4/real/effects'; nn = lambda d, t: '%d vs %d' % ncase(f'{d}/{t}/X.tsv')
    groups = [('Chchd10', [('GSE273310', 'G58R knock-in, gastrocnemius')]), ('Cox10', [('GSE224780', 'muscle knockout')]), ('Twinkle', [('GSE199201', 'K320E, muscle'), ('GSE18119', 'Deletor, array')]), ('Polg', [('CRA022003', 'D257A'), ('GSE21189', 'D257A, array')])]
    # estimation block
    ax.text(0.005, 0.925, 'Estimation: mouse skeletal muscle (model vs control)', fontsize=6.8, fontweight='bold', color=INK)
    y = 0.86
    for g, ds in groups:
        box(ax, 0.005, y - 0.04 * len(ds) + 0.005, 0.075, 0.04 * len(ds) - 0.01, g, fc='#cde2fb', ec=BLUE, bold=True)
        for i, (t, lab) in enumerate(ds): box(ax, 0.088, y - 0.04 * (i + 1) + 0.005, 0.26, 0.03, f'{t}  {lab}  ({nn(ME, t)})', fs=5.6)
        y -= 0.04 * len(ds) + 0.012
    ytop_c, ybot_c = 0.895, y + 0.012
    box(ax, 0.39, (ytop_c + ybot_c) / 2 - 0.04, 0.115, 0.08, 'Common\ncomponent ĉ\n(mean of 4 groups)', fc='#cde2fb', ec=BLUE, bold=True, fs=6); arrow(ax, 0.352, (ytop_c + ybot_c) / 2, 0.388, (ytop_c + ybot_c) / 2)
    y -= 0.02; y0n = y
    for t, lab in (('GSE156267_regrouped', 'mdx, genotype from reads'), ('GSE217928', 'denervation'), ('GSE330085', 'C26 cachexia')):
        box(ax, 0.088, y - 0.035, 0.26, 0.03, f'{t.split("_")[0]}  {lab}  ({nn(ME, t)})', fs=5.6); y -= 0.04
    box(ax, 0.005, y + 0.01, 0.075, y0n - y - 0.015, 'Non-\nprimary\nmodels', fc='#fbd9cb', ec=ORANGE, bold=True, fs=5.8)
    box(ax, 0.39, (y0n + y) / 2 - 0.04, 0.115, 0.08, 'Non-specific\ninjury\ncomponent n̂', fc='#fbd9cb', ec=ORANGE, bold=True, fs=6); arrow(ax, 0.352, (y0n + y) / 2, 0.388, (y0n + y) / 2)
    ymid = ((ytop_c + ybot_c) / 2 + (y0n + y) / 2) / 2
    box(ax, 0.535, ymid - 0.075, 0.13, 0.15, 'Target effect\nregressed on (ĉ, n̂)\nwith errors-in-variables\ncorrection\n\ncoefficient π$_c$:\nmouse mito mean = 1', fc=LIGHT, fs=5.8)
    arrow(ax, 0.507, (ytop_c + ybot_c) / 2, 0.533, ymid + 0.03); arrow(ax, 0.507, (y0n + y) / 2, 0.533, ymid - 0.03)
    # held-out block
    ax.text(0.70, 0.925, 'Held-out data: opened once (Phase 4)', fontsize=6.8, fontweight='bold')
    rows = [('P2  Conservation', [('GSE43698_mito', 'human mito'), ('GSE129811_0m', 'human mito'), ('GSE18715', 'human mito')], '> 0'), ('P3  Specificity', [('GSE43698_internal', 'mito vs dystrophy')], '> 0'),
            ('P5  Positive control (n̂)', [('GSE6011_DMD', 'human DMD'), ('GSE38417_DMD', 'human DMD'), ('GSE109178_DMD', 'human DMD')], '> 0'), ('P6  Positive control', [('GSE132234_3inhibitors', 'myotubes + inhibitors')], '> 0'), ('P7  Negative control', [('GSE221210_steady', 'exercise training')], '< 0.3')]
    yy = 0.895
    for name, ds, rule in rows:
        h = 0.03 * len(ds) + 0.028; box(ax, 0.70, yy - h, 0.295, h, '', fc='white')
        ax.text(0.706, yy - 0.014, name, fontsize=6, fontweight='bold', va='center'); ax.text(0.99, yy - 0.014, f'interval {rule}', fontsize=5.6, va='center', ha='right', color=INK2)
        for i, (t, lab) in enumerate(ds): ax.text(0.712, yy - 0.04 - 0.03 * i, f'{t.split("_")[0]}  {lab}  ({nn(TE, t)})', fontsize=5.5, va='center', color=INK2)
        arrow(ax, 0.667, ymid, 0.698, yy - h / 2); yy -= h + 0.012
    ax.text(0.70, yy - 0.012, 'Human cohorts were never used to estimate the components.\nPrediction 1 (mouse leave-one-out) became post hoc in v1.2.', fontsize=5.5, color=INK2, va='top')
    ax.text(0.005, y - 0.02, 'n: model/patient vs control samples, read from the design files of the fitted contrasts.', fontsize=5.3, color=INK2, va='top')
    # ---- timeline (tags, commit times from git)
    out = subprocess.run(['git', 'for-each-ref', 'refs/tags', '--format=%(refname:short)\t%(*objectname:short)%(objectname:short)\t%(*committerdate:iso-strict)%(committerdate:iso-strict)'], capture_output=True, text=True).stdout
    rows = []
    for l in out.strip().split('\n'):
        t, h, d = l.split('\t'); annotated = len(h) > 7; rows.append(dict(tag=t, commit=h[:7], commit_time=d[:25]))
    tl = pd.DataFrame(rows); tl['time'] = pd.to_datetime(tl.commit_time.str[:19]); tl = tl.sort_values('time'); os.makedirs('figures/data', exist_ok=True); tl.to_csv('figures/data/timeline_tags.tsv', sep='\t', index=False); src('figures/data/timeline_tags.tsv')
    first = subprocess.run(['git', 'log', '--reverse', '--format=%cI'], capture_output=True, text=True).stdout.split('\n')[0]
    desc = {'prereg-v1.0': 'Preregistration v1.0', 'prereg-v1.1': 'v1.1: corrections\nbefore estimation', 'phase3-prereg-v1.1': 'Phase 3 (mouse) results frozen:\nprediction 1 undecidable', 'prereg-v1.2': 'v1.2: mdx labels corrected\nfrom reads; P1 post hoc',
            'prereg-v1.2-clarified': 'Clarification 1:\n8 points, before opening', 'prereg-v1.2-clarified-2': 'Clarification 2: sex in GSE43698,\nafter QC, before decisions', 'phase4-results-v1.2': 'Phase 4 results\nfrozen'}
    ax2 = fig.add_axes([0.03, 0.05, 0.94, 0.27]); ax2.set_title('b  Preregistration, amendments and release (git tags; commit time, 4 December 2026, JST)', loc='left', fontsize=8, pad=4)
    t0 = tl.time.min().normalize() + pd.Timedelta(hours=8); t1 = tl.time.max().normalize() + pd.Timedelta(hours=19); ax2.set_xlim(t0, t1); ax2.set_ylim(-1.75, 2.25); ax2.axhline(0, color=INK2, lw=0.8)
    for s in ('left', 'top', 'right'): ax2.spines[s].set_visible(False)
    ax2.spines['bottom'].set_position(('data', -1.75)); ax2.set_yticks([]); ax2.xaxis.set_major_formatter(mdates.DateFormatter('%H:%M')); ax2.xaxis.set_major_locator(mdates.HourLocator(interval=1))
    lev = [1.25, -1.15, 1.25, 1.25, 1.4, -1.15, 0.36]
    for (i, r), lv in zip(enumerate(tl.itertuples()), lev):
        res = 'results' in r.tag or r.tag.startswith('phase'); ax2.plot([r.time, r.time], [0, lv * 0.72], color=GREY, lw=0.6, zorder=1); ax2.scatter([r.time], [0], s=26, color=AQUA if res else BLUE, zorder=3, edgecolor='white', linewidth=0.8, marker='s' if res else 'o')
        ha = 'right' if r.tag in ('phase4-results-v1.2',) else ('left' if r.tag != 'prereg-v1.2-clarified-2' else 'right'); dx = pd.Timedelta(minutes=-6 if ha == 'right' else 6)
        if r.tag == 'phase4-results-v1.2': ha, dx = 'left', pd.Timedelta(minutes=8)
        ax2.text(r.time + dx, lv, f'{r.tag}\n{r.commit}  {r.time:%H:%M}\n{desc[r.tag]}', fontsize=5.4, ha=ha, va='center', linespacing=1.2)
    a, b = tl.set_index('tag').time['prereg-v1.2-clarified'], tl.set_index('tag').time['phase4-results-v1.2']; ax2.axvspan(a, b, ymin=0.0, ymax=1, color='#fbd9cb', alpha=0.45, lw=0, zorder=0); ax2.text(a + (b - a) / 2, 2.05, 'held-out data open', fontsize=5.6, ha='center', color=INK2)
    ax2.axvspan(t0, a, color='#cde2fb', alpha=0.35, lw=0, zorder=0); ax2.text(t0 + pd.Timedelta(minutes=8), 2.05, f'held-out data closed (first commit of the repository: {first[:10]})', fontsize=5.6, color=INK2)
    ax2.legend(handles=[Line2D([], [], marker='o', ls='', color=BLUE, ms=4.5, label='plan (preregistration tag)'), Line2D([], [], marker='s', ls='', color=AQUA, ms=4.5, label='frozen results')], loc='lower center', bbox_to_anchor=(0.45, 0.02), fontsize=5.6, handletextpad=0.2, ncol=2)
    save(fig, 'Figure1_design_timeline')

# =============================================================================================================== Figure 2
def fig2():
    start('Figure 2'); fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.6)); fig.subplots_adjust(hspace=0.5, wspace=0.32)
    M = {'single': ('Naive projection (one component)', GREY, 'o'), 'joint': ('Joint regression, no correction', ORANGE, 's'), 'eiv': ('Errors-in-variables correction', BLUE, 'D')}
    # a: shrinkage of the projection coefficient
    d = tsv('sim/results_v1/main_summary_bias_coverage_by_design.tsv'); d = d.groupby(['twobytwo', 'effect'], sort=False)[[f'{m}_h_rnaseq_ratio' for m in M]].mean().reset_index(); ax = axs[0, 0]; x = np.arange(len(d))
    for i, (m, (lab, c, mk)) in enumerate(M.items()): ax.plot(x, d[f'{m}_h_rnaseq_ratio'], marker=mk, color=c, lw=1.2, ms=4.5, label=lab, mec='white', mew=0.6)
    ax.axhline(1, color=INK2, lw=0.6, ls='--'); ax.set_xticks(x); ax.set_xticklabels([f'n = {t.split("-")[0]}/group\neffect SD {e:g}' for t, e in zip(d.twobytwo, d.effect)]); ax.set_ylabel('Estimated coefficient ÷ true coefficient'); ax.set_ylim(0, 1.15)
    ax.legend(loc='lower right'); panel(ax, 'a', 'Attenuation of a projected coefficient', 'simulation'); ax.text(0.02, 0.96, 'first design (2 × 2 mouse data projected onto human RNA-seq)', transform=ax.transAxes, fontsize=5.6, color=INK2, va='top')
    # b: correlation between components and false positives
    d = tsv('sim/results_v1/main_summary_predictions_by_rho.tsv'); d = d.groupby('rho')[[f'{m}_P1_fe_null_sig' for m in M]].mean().reset_index(); ax = axs[0, 1]
    for m, (lab, c, mk) in M.items(): ax.plot(d.rho, d[f'{m}_P1_fe_null_sig'], marker=mk, color=c, lw=1.2, ms=4.5, label=lab, mec='white', mew=0.6)
    ax.axhline(0.05, color=INK2, lw=0.6, ls='--'); ax.text(0.9, 0.065, 'nominal 0.05', fontsize=5.6, ha='right', color=INK2); ax.set_xlabel('True correlation between the two components (ρ)'); ax.set_ylabel('False-positive rate (target has no first component)'); ax.set_ylim(-0.03, 1.05); ax.set_xticks(d.rho)
    ax.text(0.02, 0.96, 'methods as in a', transform=ax.transAxes, fontsize=5.6, color=INK2, va='top'); panel(ax, 'b', 'Correlated components and false positives', 'simulation')
    # c: similarity of leave-one-out components without a common component
    d = tsv('sim/results/loo_final_v7.tsv'); ax = axs[1, 0]; bins = np.linspace(0, 1, 41)
    ax.hist(d.corr_loo_pairs_B, bins=bins, color=ORANGE, alpha=0.85, label=f'No common component\n(median {d.corr_loo_pairs_B.median():.2f})', edgecolor='white', linewidth=0.4); ax.hist(d.corr_loo_pairs, bins=bins, color=BLUE, alpha=0.75, label=f'Common component present\n(median {d.corr_loo_pairs.median():.2f})', edgecolor='white', linewidth=0.4)
    ax.set_xlabel('Correlation between leave-one-out components'); ax.set_ylabel(f'Simulation conditions (of {len(d)})'); ax.legend(loc='upper left'); panel(ax, 'c', 'Leave-one-out components agree even under the null', 'simulation')
    # d: coverage of the adopted interval
    ax = axs[1, 1]; v10 = tsv('sim/results/loo_v10.tsv'); cols = [('2', 'hm_A_comb_cover'), ('3', 'ic_A_comb_cover'), ('5', 'hdn_A_an_cover'), ('6', 'myo_A_comb_cover'), ('7', 'ex_A_comb_cover')]; rng = np.random.default_rng(1)
    for i, (p, c) in enumerate(cols):
        for j, (dd, col, off) in enumerate(((d, GREY, -0.19), (v10, BLUE, 0.19))):
            v = dd[c].dropna().values; ax.scatter(i + off + rng.uniform(-0.13, 0.13, len(v)), v, s=3 if j == 0 else 7, color=col, alpha=0.45 if j == 0 else 0.85, linewidth=0, zorder=2); ax.plot([i + off - 0.15, i + off + 0.15], [np.median(v)] * 2, color=INK, lw=1.1, zorder=3)
    ax.axhline(0.95, color=INK2, lw=0.6, ls='--'); ax.axhline(0.90, color=INK2, lw=0.6, ls=':'); ax.text(4.48, 0.951, 'nominal', fontsize=5.4, ha='right', va='bottom', color=INK2); ax.text(4.48, 0.889, 'criterion 0.90', fontsize=5.4, ha='right', va='top', color=INK2)
    ax.set_xticks(range(5)); ax.set_xticklabels([f'P{p}' for p, _ in cols]); ax.set_ylabel('Coverage of the 95% interval'); ax.set_xlabel('Prediction'); ax.set_ylim(0.66, 1.005)
    ax.legend(handles=[Line2D([], [], marker='o', ls='', color=GREY, ms=3, label=f'{len(d)} conditions (wide range)'), Line2D([], [], marker='o', ls='', color=BLUE, ms=4, label=f'{len(v10)} conditions near the measured mouse values'), Line2D([], [], color=INK, lw=1.1, label='median')], loc='lower left'); panel(ax, 'd', 'Coverage of the adopted interval', 'simulation')
    save(fig, 'Figure2_simulations')

# =============================================================================================================== Figure 3
def fig3():
    start('Figure 3'); fig = plt.figure(figsize=(7.2, 6.6)); gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.75, left=0.2, right=0.97, top=0.95, bottom=0.07, width_ratios=[1, 1])
    # a: leave-one-out, registered vs corrected group assignment
    ax = fig.add_subplot(gs[0, 0]); reg = tsv('analysis/results/prediction1.tsv').set_index('group'); cor = tsv(f'{R4}/prediction1_posthoc.tsv').set_index('group'); G = list(cor.index)
    for i, g in enumerate(G):
        y = len(G) - 1 - i; r = cor.loc[g]; ax.plot([r.lower, r['upper']], [y + 0.16] * 2, color=BLUE, lw=1.4); ax.scatter([r.pi_c], [y + 0.16], s=22, color=BLUE, zorder=3, edgecolor='white', linewidth=0.6)
        r0 = reg.loc[g]; ax.scatter([r0.pi_c], [y - 0.16], s=22, facecolor='white', edgecolor=GREY, linewidth=1.0, zorder=3); ax.text(r0.pi_c + 0.09, y - 0.16, f'no interval ({r0.boot_fail:.0%} of resamples failed)', fontsize=5.4, color=INK2, va='center')
    zero(ax); ax.set_yticks(range(len(G))); ax.set_yticklabels(G[::-1]); ax.set_ylim(-0.6, len(G) - 0.4); ax.set_xlim(-0.35, 2.3); ax.set_xlabel('Coefficient of the component built without the group')
    ax.legend(handles=[Line2D([], [], marker='o', color=BLUE, ms=4.5, lw=1.4, label='mdx labels corrected from reads (v1.2)'), Line2D([], [], marker='o', ls='', mfc='white', mec=GREY, ms=4.5, label='group labels as registered (v1.1)')], loc='upper left', bbox_to_anchor=(-0.02, -0.16), fontsize=5.8); panel(ax, 'a', 'Leave-one-group-out', 'post hoc')
    # b: top and bottom loadings
    ax = fig.add_subplot(gs[0, 1]); c = tsv(f'{R4}/components.tsv').sort_values('c_tilde'); k = 15; d = pd.concat([c.head(k), c.tail(k)]); y = np.arange(len(d)); ax.barh(y, d.c_tilde, color=[ORANGE] * k + [BLUE] * k, height=0.72); ax.set_yticks(y); ax.set_yticklabels(d.symbol, fontsize=5.6, fontstyle='italic')
    zero(ax); ax.set_xlabel('Loading c̃ (log2 difference)'); ax.set_ylim(-0.7, len(d) - 0.3); panel(ax, 'b', f'{k} largest and {k} smallest loadings of {len(c):,} genes', 'post hoc')
    # c: concentration of gene sets in the loading
    ax = fig.add_subplot(gs[1, 0]); m = tsv(f'{R4}/module_concentration.tsv'); m = m[m.component == 'c̃'].copy(); m['name'] = m.gene_set.map(geneset_en); m = m.sort_values('auc'); y = np.arange(len(m))
    ax.hlines(y, 0.5, m.auc, color=GRID, lw=1.2); ax.scatter(m.auc, y, s=26, color=[BLUE if a >= 0.5 else ORANGE for a in m.auc], zorder=3, edgecolor='white', linewidth=0.6); ax.axvline(0.5, color=GREY, lw=0.6)
    for yy, r in zip(y, m.itertuples()): ax.text(1.02, yy, f'n = {r.n_in_universe}', fontsize=5.4, color=INK2, va='center')
    ax.set_yticks(y); ax.set_yticklabels(m.name, fontsize=5.8); ax.set_xlim(0.28, 1.12); ax.set_xticks([0.3, 0.5, 0.7, 0.9]); ax.set_xlabel('AUC of the gene set in the ranked loading (0.5 = no concentration)'); panel(ax, 'c', 'Gene sets in the loading', 'secondary')
    # d: dataset-level coefficients (leave-one-out for mito datasets)
    ax = fig.add_subplot(gs[1, 1]); e = tsv(f'{EX}/E2_coefficients.tsv'); e = e[e.dataset.str.startswith('Mouse')].iloc[::-1].reset_index(drop=True)
    for y, r in e.iterrows():
        col = BLUE if 'mito' in r.dataset else ORANGE; lo, hi = max(r.pi_c_lo, -4), min(r.pi_c_hi, 4); ax.plot([lo, hi], [y] * 2, color=col, lw=1.3); ax.scatter([r.pi_c], [y], s=20, color=col, zorder=3, edgecolor='white', linewidth=0.6)
    lab = [d.replace('Mouse mito (leave-one-out): ', '').replace('Mouse non-primary: ', '') for d in e.dataset]; zero(ax); ax.set_yticks(range(len(e))); ax.set_yticklabels(lab, fontsize=5.8); ax.set_xlabel('Coefficient π$_c$ of the common component'); ax.set_xlim(-3.9, 2.4)
    ax.legend(handles=[Line2D([], [], marker='o', color=BLUE, ms=4, lw=1.3, label='mitochondrial model (component without its group)'), Line2D([], [], marker='o', color=ORANGE, ms=4, lw=1.3, label='non-primary model (part of n̂)')], loc='upper left', bbox_to_anchor=(-0.02, -0.16), fontsize=5.6); panel(ax, 'd', 'Coefficient by dataset', 'exploratory')
    save(fig, 'Figure3_mouse_component')
FIGS = {'1': fig1, '2': fig2, '3': fig3}
if __name__ == '__main__':
    exec(open('figures/make_figures_b.py').read()) if os.path.exists('figures/make_figures_b.py') else None
    for k in (sys.argv[1:] or list(FIGS)): FIGS[k]()
    if not sys.argv[1:]: write_sources()
