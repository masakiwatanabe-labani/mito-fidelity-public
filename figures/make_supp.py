#!/usr/bin/env python3
"""Supplementary figures S1-S11 (revision 3, instruction v15: numbered in the order of first citation in the text; S10 and
S11 added with post hoc items 9 and 11).
Usage (from the repository root): env/venv/bin/python figures/make_supp.py
S1 reads at the mdx site (GSE156267); S2 all registered sensitivity analyses; S3 readings by true coefficient in simulation
(post hoc); S4 indicator genes, all rows; S5 patient-level coefficient against GDF15; S6 gene-set slopes, all rows; S7 OXPHOS,
all rows; S8 sex genes in GSE43698; S9 GSE156267 by the two genotype assignments (post hoc).
No status tag inside the images (figures/common.py, SHOW_STATUS_TAG = False; the status is given in the legends); text sizes
are scaled by FONT_SCALE of figures/common.py. S3 and S9 are drawn from the result files of the
post hoc analyses (analysis/posthoc/), whose code is not changed; until revision 2 they were drawn by 01_summarize.py and
06_label_checks.py as Figures S8 and S10."""
import sys
sys.path.insert(0, 'figures')
from common import *
from common import write_sources
from matplotlib.lines import Line2D
from matplotlib.patches import Patch


def figS5():
    start('Supplementary Figure S5')
    E4 = tsv(f'{EX}/E4_per_patient.tsv')
    fig, axs = plt.subplots(1, 3, figsize=(W, 2.6), sharey=True)
    fig.subplots_adjust(wspace=0.08, bottom=0.20, top=0.90, left=0.088, right=0.985)
    gcol = lambda g: ORANGE if 'non_primary' in g else BLUE
    for ax, (ds, lab) in zip(axs, ((['GSE43698 mito', 'GSE43698 dystrophy'], 'GSE43698'), (['GSE129811'], 'GSE129811'), (['GSE18715'], 'GSE18715'))):
        d = E4[E4.dataset.isin(ds)]
        for r in d.itertuples():
            mk = 'o' if 'TK2' in r.group else 's' if 'deletion' in r.group else 'D' if 'non_primary' in r.group else 'o'
            ax.plot([r.log2diff_GDF15] * 2, [r.pi_c_lo, r.pi_c_hi], color=gcol(r.group), lw=0.6)
            ax.scatter([r.log2diff_GDF15], [r.pi_c], s=20, marker=mk, color=gcol(r.group), edgecolor='white', linewidth=0.5, zorder=3)
        zero(ax, vertical=False)
        zero(ax)
        ax.set_xlabel(gene('GDF15') + ', log2 difference from the control mean' if lab == 'GSE129811' else '')
        ax.text(0.5, 1.02, f'{lab} ({d.n_controls.iloc[0]} controls)', transform=ax.transAxes, va='bottom', ha='center', fontsize=FS(6))
    axs[0].set_ylabel('Patient-level coefficient π$_c$')
    axs[0].legend(handles=[Line2D([], [], marker='o', ls='', color=BLUE, ms=4, label='TK2 deficiency'), Line2D([], [], marker='s', ls='', color=BLUE, ms=4, label='mtDNA deletion'),
                           Line2D([], [], marker='D', ls='', color=ORANGE, ms=4, label='dystrophy')], loc='lower right', fontsize=FS(5.4))
    save(fig, 'FigureS5_patient_level', main=False)


def figS1():
    start('Supplementary Figure S1')
    g = tsv('analysis/v2/mdx_genotype.tsv')
    fig, ax = plt.subplots(figsize=(4.6, 2.8))
    fig.subplots_adjust(left=0.13, right=0.97, bottom=0.165, top=0.96)
    regs = ['Control', 'miR-133b-/-', 'mdx', 'mdx/miR-133b-/-']
    g['x'] = g.registered.map({r: i for i, r in enumerate(regs)})
    g = g.sort_values(['x', 'run'])
    g['pos'] = g.x + (g.groupby('x').cumcount() - 1.5) * 0.2
    ax.bar(g.pos, g['C'], width=0.17, color=BLUE, label='C (wild type)')
    ax.bar(g.pos, -g['T'], width=0.17, color=ORANGE, label='T (mdx, nonsense)')
    zero(ax, vertical=False, color=INK2)
    for r in g.itertuples():
        if r.C + r.T == 0:
            ax.text(r.pos, 0.6, 'no\nreads', fontsize=FS(4.8), ha='center', va='bottom', color=INK2)
    ax.set_xticks(range(4))
    ax.set_xticklabels([r.replace('mdx', '$\\mathit{mdx}$').replace('miR-133b-/-', 'miR-133b$^{-/-}$') for r in regs])
    ax.set_xlabel('Genotype registered in GEO (GSE156267)')
    ax.set_ylabel('Reads at the mdx site (' + gene('Dmd') + ' exon 23)')
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f'{abs(int(v))}'))
    ax.legend(loc='upper right', fontsize=FS(5.8))
    save(fig, 'FigureS1_mdx_reads', main=False)


def figS8():
    start('Supplementary Figure S8')
    s = tsv('analysis/p4/real/qc/GSE43698_sex_call.tsv')
    sg = tsv('analysis/p4/real/qc/sex_genes.tsv')
    sg = sg[sg.dataset == 'GSE43698'].pivot_table(index='sample', columns='gene', values='value')
    s['XIST'] = s.gsm.map(sg.XIST)
    s['Y'] = s.gsm.map(sg[['RPS4Y1', 'DDX3Y', 'KDM5D', 'UTY', 'EIF1AY']].mean(1))
    fig, ax = plt.subplots(figsize=(4.8, 3.15))
    fig.subplots_adjust(left=0.12, right=0.62, bottom=0.155, top=0.96)
    for reg, col in (('male', BLUE), ('female', ORANGE)):
        d = s[s.sex_registered == reg]
        dis = d.sex_registered != d.sex_expr
        ax.scatter(d.Y[~dis], d.XIST[~dis], s=22, color=col, edgecolor='white', linewidth=0.5, label=f'registered {reg}')
        ax.scatter(d.Y[dis], d.XIST[dis], s=30, facecolor='white', edgecolor=col, linewidth=1.2, marker='D')
    # discordant samples: numbered in the plot, listed outside the frame (no overlapping sample names)
    dd = s[s.sex_registered != s.sex_expr].sort_values(['XIST', 'Y'], ascending=[False, True]).reset_index(drop=True)
    lines = []
    for i, r in dd.iterrows():
        off = {2: (-14, -10), 4: (10, 12)}.get(i, (6, 0))
        ax.annotate(str(i + 1), (r.Y, r.XIST), xytext=off, textcoords='offset points', fontsize=FS(5.6), va='center', fontweight='bold',
                    arrowprops=dict(arrowstyle='-', color=GREY, lw=0.4, shrinkA=0, shrinkB=3) if i in (2, 4) else None)
        grp = r.group.split(' (')[0].replace('Muscular Dystrophy', 'MD').replace(' deficiency', '')
        lines.append(f'{i + 1}  {r.gsm}, {grp}\n    registered {r.sex_registered}')
    ax.text(1.04, 0.62, 'Registered sex disagrees\nwith expression:\n\n' + '\n'.join(lines), transform=ax.transAxes, fontsize=FS(5.3), va='top', linespacing=1.25)
    xx = np.array([5.5, 10.5])
    ax.plot(xx, xx + 0.94, color=INK2, lw=0.6, ls='--')
    ax.set_xlabel('Mean of five Y-linked genes (log2 intensity)')
    ax.set_ylabel(gene('XIST') + ' (log2 intensity)')
    h = ax.get_legend_handles_labels()[0] + [Line2D([], [], marker='D', ls='', mfc='white', mec=INK2, ms=4.5, label='registered sex disagrees'),
                                             Line2D([], [], color=INK2, lw=0.6, ls='--', label='cut-off (score 0.94)')]
    ax.legend(handles=h, loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize=FS(5.4))
    save(fig, 'FigureS8_GSE43698_sex', main=False)


def figS2():
    start('Supplementary Figure S2')
    rows = sensitivity_grid()
    fig = plt.figure(figsize=(W, 7.1))
    ax = fig.add_axes([0.42, 0.105, 0.57, 0.79])
    draw_grid(ax, rows, fs=5.6)
    grid_legend(ax, loc='lower left', bbox_to_anchor=(0.012, 0.008), bbox_transform=fig.transFigure, ncol=3)   # under the grid: no room beside the row names
    fig.text(0.012, 0.985, 'Numbers as in the preregistration; a, b, c: variants of one\nregistered analysis. Analyses 6 and 12 are reported with\nthe main results and the gene-set analysis; 11 does not\napply to the real data. 7: GSM8425985, named in the\nregistration, is not in the contrast behind the component;\nits exclusion is in the Dele1 interaction analysis.', fontsize=FS(5.4), color=INK2, va='top')
    save(fig, 'FigureS2_sensitivity_all', main=False)


def all_rows(E1):
    order = [d for c, _ in CLASSES for d in dict.fromkeys(E1[E1.cls == c].dataset)]
    cls = E1.drop_duplicates('dataset').set_index('dataset').cls.reindex(order).values
    return order, cls


def figS6():
    start('Supplementary Figure S6')
    E1 = tsv(f'{EX}/E1_gene_set_fits.tsv')
    order, cls = all_rows(E1)
    sets = [s for s in dict.fromkeys(E1.gene_set) if s != 'All genes']
    M = E1.pivot(index='dataset', columns='gene_set', values='slope').reindex(index=order, columns=sets)
    nG = E1.groupby('gene_set').n_genes.max()
    fig = plt.figure(figsize=(5.3, 7.4))
    ax = fig.add_axes([0.40, 0.095, 0.45, 0.745])
    im = heat(ax, M, 1.5)
    ax.set_xticklabels([f'{SET_SHORT[s]} ({count(nG[s])})' for s in sets], rotation=55, ha='left', fontsize=FS(5.6))
    ax.xaxis.tick_top()
    ax.set_yticklabels([short(d) for d in order], fontsize=FS(5.4))
    group_lines(ax, cls)
    cax = fig.add_axes([0.40, 0.071, 0.45, 0.008])
    cb = fig.colorbar(im, cax=cax, orientation='horizontal')
    cb.set_label(f'Slope of the effect on the loading c̃ within the set;\ncolour scale ends at ±1.5 ({int((M.abs() > 1.5).sum().sum())} cells beyond), numbers give the value.', fontsize=FS(5.4))
    cb.ax.tick_params(labelsize=FS(5.2), length=2)
    cb.outline.set_visible(False)
    save(fig, 'FigureS6_gene_sets_all', main=False)


S6ROWS = [('GSE273310', 'Chchd10 GSE273310', 'm'), ('GSE224780', 'Cox10 GSE224780', 'm'), ('GSE199201', 'Twinkle GSE199201', 'm'), ('GSE18119', 'Twinkle GSE18119 (array)', 'm'),
          ('PRJEB73353', 'Twinkle PRJEB73353 (sensitivity 17)', 'm'), ('CRA022003', 'Polg (muscle) CRA022003', 'm'), ('GSE21189', 'Polg GSE21189 (array)', 'm'), None,
          ('GSE156267_regrouped', 'mdx GSE156267', 'm'), ('GSE217928', 'denervation GSE217928', 'm'), ('GSE330085', 'C26 GSE330085', 'm'), None,
          ('GSE43698_mito', 'GSE43698 mito vs control', 'h'), ('GSE129811_0m', 'GSE129811', 'h'), ('GSE18715', 'GSE18715 (POLG)', 'h'), ('GSE1462', 'GSE1462', 'h'), ('GSE42986_muscle', 'GSE42986', 'h'), None,
          ('GSE43698_internal', 'GSE43698 mito vs dystrophy', 'h'), None,
          ('GSE43698_dystrophy', 'GSE43698 dystrophies vs control', 'h'), ('GSE6011_DMD', 'GSE6011 DMD', 'h'), ('GSE38417_DMD', 'GSE38417 DMD', 'h'), ('GSE109178_DMD', 'GSE109178 DMD', 'h'),
          ('GSE115650_FSHD', 'GSE115650 FSHD', 'h'), ('GSE184951_DM1', 'GSE184951 DM1', 'h'), ('GSE201255_CDM', 'GSE201255 congenital DM', 'h'), ('GSE201255_DM1', 'GSE201255 DM1', 'h'), ('GSE202745_LGMD', 'GSE202745 LGMD-R12', 'h'), None,
          ('GSE132234_3inhibitors', 'Myotubes, 3 inhibitors', 'm'), ('GSE132234_piericidin', 'Myotubes, piericidin', 'm'), ('GSE132234_antimycin', 'Myotubes, antimycin', 'm'), ('GSE132234_oligomycin', 'Myotubes, oligomycin', 'm'),
          ('GSE221210_steady', 'Exercise training GSE221210', 'm')]


def figS4():
    start('Supplementary Figure S4')
    I = tsv(f'{R4}/indicator_genes.tsv')
    I['sig'] = (I.lower > 0) | (I.upper < 0)
    IND = ['Fgf21', 'Gdf15', 'Atf4', 'Atf5', 'Ddit3', 'Asns', 'Psat1', 'Phgdh', 'Mthfd2', 'Shmt2', 'Trib3']
    rr = [r for r in S6ROWS if r]
    Mi = I.pivot(index='dataset', columns='gene', values='log2_diff').reindex(index=[r[0] for r in rr], columns=IND)
    S = I.pivot(index='dataset', columns='gene', values='sig').reindex(index=Mi.index, columns=IND).fillna(False)
    fig = plt.figure(figsize=(5.9, 7.4))
    ax = fig.add_axes([0.355, 0.105, 0.595, 0.83])
    im = heat(ax, Mi, 4, fmt='{:+.1f}', star=S, fs=4.6)
    ax.set_xticklabels([g.upper() for g in IND], rotation=40, ha='left', fontsize=FS(5.8), fontstyle='italic')
    ax.xaxis.tick_top()
    ax.set_yticklabels([r[1] for r in rr], fontsize=FS(5.4))
    k = 0
    for r in S6ROWS:
        if r is None:
            ax.axhline(k - 0.5, color=INK2, lw=0.7)
        else:
            k += 1
    cax = fig.add_axes([0.355, 0.082, 0.595, 0.008])
    cb = fig.colorbar(im, cax=cax, orientation='horizontal')
    cb.set_label('log2 difference, disease or model vs control; colour scale ends at ±4, numbers give\nthe value.  * 95% interval excludes 0;  · not tested', fontsize=FS(5.4))
    cb.ax.tick_params(labelsize=FS(5.2), length=2)
    cb.outline.set_visible(False)
    save(fig, 'FigureS4_indicator_genes_all', main=False)


def figS7():
    start('Supplementary Figure S7')
    E6 = tsv(f'{EX}/E6_oxphos_direction.tsv')
    E1 = tsv(f'{EX}/E1_gene_set_fits.tsv')
    order, cls = all_rows(E1)
    sty = lambda d: BLUE if ('mito' in d and 'dystrophy' not in d) else ORANGE if ('dystrophy' in d or 'non-primary' in d) else AQUA
    fig = plt.figure(figsize=(5.4, 6.3))
    ax = fig.add_axes([0.40, 0.084, 0.58, 0.838])
    y = np.arange(len(order))
    for off, name, mk, fill in ((-0.17, 'OXPHOS (MitoCarta3.0)', 'o', True), (0.17, 'Mitochondrial translation (MitoCarta3.0)', 'D', False)):
        d = E6[E6.gene_set == name].set_index('dataset').reindex(order)
        for yi, (ds, r) in zip(y, d.iterrows()):
            c = sty(ds)
            ax.plot([r.lo, r.hi], [yi + off] * 2, color=c, lw=1.1)
            ax.scatter([r.median_log2FC], [yi + off], s=18 if fill else 14, marker=mk, facecolor=c if fill else 'white', edgecolor='white' if fill else c,
                       linewidth=0.6 if fill else 1.0, zorder=3)
    group_lines(ax, cls, color=GRID)
    zero(ax)
    ax.set_yticks(y)
    ax.set_yticklabels([short(d) for d in order], fontsize=FS(5.4))
    ax.set_ylim(len(order) - 0.4, -0.6)
    ax.set_xlabel('Median log2 difference of the gene set')
    fig.legend(handles=[Line2D([], [], marker='o', color=INK2, ms=4, lw=1.1, label='OXPHOS'), Line2D([], [], marker='D', color=INK2, mfc='white', ms=3.6, lw=1.1, label='Mitochondrial translation'),
                        Patch(fc=BLUE, label='mitochondrial disease or model'), Patch(fc=ORANGE, label='injury model or non-mitochondrial muscle disease'), Patch(fc=AQUA, label='myotubes / exercise')],
               loc='upper left', bbox_to_anchor=(0.01, 0.996), fontsize=FS(5.4), ncol=3, columnspacing=1.0)
    save(fig, 'FigureS7_oxphos_all', main=False)


def figS3():
    """Readings by bin of the true coefficient (post hoc item 1). Drawn from the rows 'pooled, by bin of the true value' of
    analysis/posthoc/01_false_nonconservation.tsv (fractions stored with four decimals)."""
    start('Supplementary Figure S3')
    D = tsv('analysis/posthoc/01_false_nonconservation.tsv')
    D = D[D.level == 'pooled, by bin of the true value']
    SIMS = {'v10': '40 conditions near the measured values (two-component)', 'v7': '500 conditions, wide range (two-component)', 'one': '500 conditions, one-component design'}
    Q = {'hm_A': 'Conservation in patients (3 cohorts combined)', 'hm_no18715_A': 'Conservation in patients, without GSE18715', 'ic_A': 'Mitochondrial myopathy vs dystrophy'}
    BL = ['0.10–0.15', '0.15–0.20', '0.20–0.25', '0.25–0.30', '0.30–0.40', '0.40–0.60']
    COL = {'frac_supported': BLUE, 'frac_inconclusive': YELLOW, 'frac_no_effect': PURPLE}
    LAB = {'frac_supported': 'supported', 'frac_inconclusive': 'inconclusive', 'frac_no_effect': 'no effect of meaningful size (fraction printed above the bar when >= 0.005)'}
    H = 2.4 * len(SIMS) + 0.9
    fig, axs = plt.subplots(len(SIMS), 3, figsize=(W, H), squeeze=False)
    fig.subplots_adjust(left=0.085, right=0.987, bottom=1.2 / H, top=1 - 0.55 / H, wspace=0.12, hspace=0.78)
    for i, sim in enumerate(SIMS):
        for j, q in enumerate(Q):
            ax = axs[i, j]
            b = D[(D.simulation == sim) & (D.quantity == q)].set_index('bin').reindex(BL)
            assert b.n_replicates.notna().all(), (sim, q)
            bot = np.zeros(len(b))
            for k in COL:
                ax.bar(range(len(b)), b[k].fillna(0), bottom=bot, color=COL[k], width=0.82, edgecolor='white', linewidth=0.6, label=LAB[k])
                bot += b[k].fillna(0).values
            for xk, (n, ne) in enumerate(zip(b.n_replicates.astype(int), b.frac_no_effect)):
                ax.text(xk, 1.015, f'n=\n{count(n)}' if n else 'n=\n0', ha='center', va='bottom', fontsize=FS(4.2), color=INK2, linespacing=0.95)   # on two lines: five-digit counts do not fit side by side
                if n and ne >= 0.005:
                    ax.text(xk, 1.135, num(f'{ne:.2f}'), ha='center', va='bottom', fontsize=FS(4.6), color=PURPLE)
            ax.axvline(3.5, color=INK2, lw=0.6, ls='--')
            ax.set_ylim(0, 1.17)
            ax.set_xticks(range(len(b)))
            ax.set_xticklabels([x.replace('–', '–\n') for x in BL], fontsize=FS(4.8))
            ax.set_yticks([0, 0.5, 1])
            if j:
                ax.set_yticklabels([])
            else:
                ax.set_ylabel('Fraction of replicates')
            ax.set_title(Q[q], fontsize=FS(5.8), pad=11)
            if i == len(SIMS) - 1:
                ax.set_xlabel('True coefficient\n(as defined by regression)')
            if j == 0:
                ax.text(-0.02, 1.27, SIMS[sim], transform=ax.transAxes, fontsize=FS(6.2), fontweight='bold', va='bottom')
    axs[-1, 1].legend(loc='upper center', bbox_to_anchor=(0.5, -0.56), ncol=3, fontsize=FS(5.6))
    save(fig, 'FigureS3_readings_by_truth', main=False)


def figS9():
    """GSE156267: principal components and marker genes by the two genotype assignments (post hoc item 6). Same computation as
    analysis/posthoc/06_label_checks.py (log2(TPM + 1), genes with mean TPM >= 1, centred by gene); the scores are checked
    against analysis/posthoc/06_GSE156267_pca.tsv."""
    start('Supplementary Figure S9')
    g = tsv('analysis/v2/mdx_genotype.tsv')
    cls_reg = np.where(g.registered.str.startswith('mdx'), 'mdx', 'wt')
    tpm = tsv('pipeline/gene_level/GSE156267_gene_tpm.tsv')
    sym = tpm.symbol
    X = np.log2(tpm[g.run].values + 1)
    keep = tpm[g.run].values.mean(1) >= 1
    Z = X[keep] - X[keep].mean(1, keepdims=True)
    U_, S_, Vt = np.linalg.svd(Z, full_matrices=False)
    pc = (Vt[:2] * S_[:2, None]).T
    ve = S_ ** 2 / (S_ ** 2).sum()
    ref = tsv('analysis/posthoc/06_GSE156267_pca.tsv').set_index('run').reindex(g.run)
    assert np.abs(pc - ref[['PC1', 'PC2']].values).max() < 6e-4, 'scores differ from 06_GSE156267_pca.tsv'
    per = tsv('analysis/posthoc/06_GSE156267_samples.tsv').set_index('run').reindex(g.run)
    dmd, my = tpm.loc[(sym == 'Dmd').values, g.run].values[0], tpm.loc[(sym == 'Myh3').values, g.run].values[0]
    assert np.abs(dmd - per.Dmd_tpm.values).max() < 6e-4 and np.abs(my - per.Myh3_tpm.values).max() < 6e-4
    fig, axs = plt.subplots(1, 3, figsize=(W, 3.1))
    fig.subplots_adjust(left=0.08, right=0.987, bottom=0.30, top=0.86, wspace=0.34)
    MK = {'Control': 'o', 'miR-133b-/-': 's', 'mdx': '^', 'mdx/miR-133b-/-': 'D'}
    for ax, (ttl, cls) in zip(axs[:2], (('Coloured by genotype from reads', g.genotype_from_reads.fillna('no read').values), ('Coloured by registered genotype', cls_reg))):
        for i in range(16):
            ax.scatter(pc[i, 0], pc[i, 1], s=22, color={'mdx': ORANGE, 'wt': BLUE, 'no read': GREY}[cls[i]], marker=MK[g.registered.iloc[i]], edgecolor='white', linewidth=0.5)
        ax.set_title(ttl, fontsize=FS(7))
        ax.set_xlabel('PC1 (' + num(f'{ve[0]:.0%}') + ' of variance)')
        ax.set_ylabel('PC2 (' + num(f'{ve[1]:.0%}') + ')')
    axs[0].legend(handles=[Line2D([], [], marker='o', ls='', color=ORANGE, ms=4, label='mdx'), Line2D([], [], marker='o', ls='', color=BLUE, ms=4, label='wild type'),
                           Line2D([], [], marker='o', ls='', color=GREY, ms=4, label='no read at the site')], fontsize=FS(5.5), loc='upper center', bbox_to_anchor=(0.5, -0.24), ncol=3, columnspacing=1.0, handletextpad=0.3)
    axs[1].legend(handles=[Line2D([], [], marker=m, ls='', color=INK2, ms=3.5, label=k) for k, m in MK.items()], fontsize=FS(5.2), loc='upper center', bbox_to_anchor=(0.5, -0.24), ncol=4,
                  columnspacing=0.8, handletextpad=0.2, title='registered group (marker shape, all panels)', title_fontsize=FS(5.2))
    ax = axs[2]
    for i in range(16):
        ax.scatter(dmd[i], my[i], s=22, color={'mdx': ORANGE, 'wt': BLUE}.get(g.genotype_from_reads.iloc[i], GREY), marker=MK[g.registered.iloc[i]], edgecolor='white', linewidth=0.5)
    ax.set_yscale('log')
    ax.set_xlabel(gene('Dmd') + ' (TPM)')
    ax.set_ylabel(gene('Myh3') + ' (TPM, log scale)')
    ax.set_title('Dystrophin and a\nregeneration marker', fontsize=FS(7))
    save(fig, 'FigureS9_GSE156267_labels', main=False)


def figS10():
    """Differences between correlations (post hoc item 9). Drawn from analysis/posthoc/09_correlation_differences.tsv
    (statistic = pearson; values stored with four decimals). Nothing is recomputed here."""
    start('Supplementary Figure S10')
    D = tsv('analysis/posthoc/09_correlation_differences.tsv', keep_default_na=False)
    D = D[(D.statistic == 'pearson') & D.quantity.str.startswith('d_')]
    QL = {'d_c_minus_mdx': ('ĉ − mdx', ORANGE), 'd_c_minus_nhat': ('ĉ − n̂', PURPLE)}
    SC = [('stress-response core', 'Stress-response core genes'), ('all genes', 'All analysis genes')]
    fig, axs = plt.subplots(2, 1, figsize=(W, 5.7), sharex=True)
    fig.subplots_adjust(left=0.30, right=0.775, bottom=0.165, top=0.945, hspace=0.25)
    for ax, letter, (sc, ttl) in zip(axs, 'ab', SC):
        d = D[D.scope == sc].reset_index(drop=True)
        assert len(d) == 6 and list(d.quantity) == list(QL) * 3
        labs = []
        for i, r in d.iterrows():
            y = i + (i // 2) * 0.5
            lab, col = QL[r.quantity]
            ax.plot([r.lower, r.upper], [y, y], color=col, lw=1.3, solid_capstyle='butt', zorder=2)
            ax.plot(r.boot_median, y, 'o', ms=4.2, mfc='white', mec=col, mew=0.9, zorder=3)
            ax.plot(r.value, y, 'D', ms=4.2, color=col, mec='white', mew=0.4, zorder=4)
            rd = r.reading
            ax.annotate(rd, (1, y), xycoords=('axes fraction', 'data'), xytext=(5, 0), textcoords='offset points', va='center', ha='left',
                        fontsize=FS(6), color=INK if rd != 'withheld' else GREY, fontweight='bold' if rd != 'withheld' else 'normal', annotation_clip=False)
            labs.append((y, f'{r.cohort},\nn = {count(r.n_genes)}:  {lab}' if i % 2 == 0 else lab))   # cohort on its own line
        zero(ax, color=INK2, lw=0.7)
        ax.set_ylim(max(y for y, _ in labs) + 0.6, -0.6)
        ax.set_yticks([y for y, _ in labs])
        ax.set_yticklabels([l for _, l in labs], fontsize=FS(6), linespacing=1.0)
        ax.tick_params(axis='y', length=0)
        ax.grid(axis='x', color=GRID, lw=0.4)
        ax.set_axisbelow(True)
        panel(ax, letter, ttl, tag='post hoc', pad=15)
        ax.annotate('Reading', (1, 1), xycoords='axes fraction', xytext=(5, 3), textcoords='offset points', fontsize=FS(6), color=INK2, va='bottom', annotation_clip=False)
    ax = axs[1]
    ax.set_xlabel('Difference of Pearson correlations')
    lo, hi = float(D.lower.min()), float(D.upper.max())
    ax.set_xlim(np.floor(lo * 10 - 0.5) / 10, np.ceil(hi * 10 + 0.5) / 10)
    ax.annotate('common component closer', (0, 0), xycoords=('data', 'axes fraction'), xytext=(6, -30), textcoords='offset points', ha='left', va='top', fontsize=FS(6), color=INK2, annotation_clip=False)
    ax.annotate('mdx / injury component closer', (0, 0), xycoords=('data', 'axes fraction'), xytext=(-6, -30), textcoords='offset points', ha='right', va='top', fontsize=FS(6), color=INK2, annotation_clip=False)
    h = [Line2D([], [], marker='D', ls='', color=INK2, ms=4, label='point estimate (original effects)'), Line2D([], [], marker='o', ls='', mfc='white', mec=INK2, ms=4, label='median of 1000 resamples'),
         Line2D([], [], color=INK2, lw=1.3, label='2.5th to 97.5th percentile of the resamples'), Line2D([], [], color=ORANGE, lw=1.3, label='ĉ − mdx'), Line2D([], [], color=PURPLE, lw=1.3, label='ĉ − n̂')]
    fig.legend(handles=h, loc='lower center', ncol=5, fontsize=FS(5.6), columnspacing=1.0, handletextpad=0.4, bbox_to_anchor=(0.5, 0.005))
    save(fig, 'FigureS10_correlation_differences', main=False)


def figS11():
    """Simulation of a target that carries only the injury component (post hoc item 11). Drawn from
    analysis/posthoc/11_injury_only_target.tsv (three cohorts combined, true coefficient of the common component 0, pooled over
    the 40 conditions). Nothing is recomputed here."""
    start('Supplementary Figure S11')
    D = tsv('analysis/posthoc/11_injury_only_target.tsv', keep_default_na=False)
    D = D[(D.set == 'Z') & (D.quantity == 'hm') & (D.level == 'pooled over 40 conditions')].copy()
    for c in ('b', 'mean_est', 'p025_est', 'p975_est', 'frac_upper_lt_0', 'frac_lower_gt_0', 'n_replicates'):
        D[c] = D[c].astype(float)
    D = D.sort_values('b'); assert len(D) == 5
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(W, 3.5))
    fig.subplots_adjust(left=0.115, right=0.985, bottom=0.235, top=0.865, wspace=0.27)
    zero(a1, vertical=False, color=INK2, lw=0.7)
    a1.vlines(D.b, D.p025_est, D.p975_est, color=BLUE, lw=1.3, zorder=2)
    a1.plot(D.b, D.mean_est, 'o', ms=4.5, color=BLUE, mec='white', mew=0.5, zorder=3)
    a1.set_ylabel('Estimated coefficient of the common component\n(true coefficient 0)')
    lim = max(0.12, float(np.abs(D[['p025_est', 'p975_est']].values).max()) * 1.15)
    a1.set_ylim(-lim, lim)
    a1.legend(handles=[Line2D([], [], marker='o', ls='', color=BLUE, ms=4.5, label='mean of the replicates'),
                       Line2D([], [], color=BLUE, lw=1.3, label='2.5th to 97.5th percentile of the replicates')], loc='upper left', fontsize=FS(5.6), handlelength=1.4)
    panel(a1, 'a', 'Estimate for a target with\n    the injury component only', tag='post hoc', pad=15)
    a2.axhline(0.025, color=INK2, lw=0.7, ls='--', zorder=1)
    a2.text(0.02, 0.0255, 'nominal 0.025', transform=a2.get_yaxis_transform(), fontsize=FS(5.4), color=INK2, va='bottom', ha='left')
    a2.plot(D.b, D.frac_upper_lt_0, '-s', ms=4, lw=0.9, color=ORANGE, mec='white', mew=0.5, label='upper limit below 0', zorder=3)
    a2.plot(D.b, D.frac_lower_gt_0, '-o', ms=4, lw=0.9, color=PURPLE, mec='white', mew=0.5, label='lower limit above 0', zorder=3)
    a2.set_ylim(0, max(0.06, float(D[['frac_upper_lt_0', 'frac_lower_gt_0']].values.max()) * 1.25))
    a2.set_ylabel('Fraction of replicates')
    a2.legend(loc='upper left', bbox_to_anchor=(0.0, 1.0), fontsize=FS(5.6), handlelength=1.6)
    panel(a2, 'b', 'Intervals that do not contain 0', tag='post hoc', pad=15)
    for ax in (a1, a2):
        ax.set_xticks(list(D.b))
        ax.set_xlabel('True coefficient of the injury\ncomponent of the target, b')
        ax.set_xlim(-0.75, 1.75)
    fig.text(0.985, 0.03, f'Three cohorts combined; {count(int(D.n_replicates.iloc[0]))} replicates per value of b (40 conditions by 300 replicates)', fontsize=FS(5.4), color=INK2, ha='right', va='bottom')
    save(fig, 'FigureS11_injury_only_target', main=False)


if __name__ == '__main__':
    for f in (figS1, figS2, figS3, figS4, figS5, figS6, figS7, figS8, figS9, figS10, figS11):
        f()
    write_sources('supplementary figures')
