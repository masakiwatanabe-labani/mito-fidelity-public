#!/usr/bin/env python3
"""Supplementary figures S1-S7 (revision 2, instruction v13).
Usage (from the repository root): env/venv/bin/python figures/make_supp.py
S1 patient-level coefficient against GDF15; S2 reads at the mdx site (GSE156267); S3 sex genes in GSE43698;
S4 all registered sensitivity analyses; S5 gene-set slopes, all rows; S6 indicator genes, all rows; S7 OXPHOS, all rows."""
import sys
sys.path.insert(0, 'figures')
from common import *
from common import write_sources
from matplotlib.lines import Line2D
from matplotlib.patches import Patch


def figS1():
    start('Supplementary Figure 1')
    E4 = tsv(f'{EX}/E4_per_patient.tsv')
    fig, axs = plt.subplots(1, 3, figsize=(W, 2.9), sharey=True)
    fig.subplots_adjust(wspace=0.08, bottom=0.17, top=0.80, left=0.075, right=0.985)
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
        ax.text(0.5, 1.02, f'{lab} ({d.n_controls.iloc[0]} controls)', transform=ax.transAxes, va='bottom', ha='center', fontsize=6)
    axs[0].set_ylabel('Patient-level coefficient π$_c$')
    axs[0].legend(handles=[Line2D([], [], marker='o', ls='', color=BLUE, ms=4, label='TK2 deficiency'), Line2D([], [], marker='s', ls='', color=BLUE, ms=4, label='mtDNA deletion'),
                           Line2D([], [], marker='D', ls='', color=ORANGE, ms=4, label='dystrophy')], loc='lower right', fontsize=5.4)
    fig.text(0.012, 0.9, 'Patient-level coefficient against ' + gene('GDF15') + ' induction', fontsize=8, fontweight='bold')
    fig.text(0.012, 0.965, 'EXPLORATORY', fontsize=5.0, color='white', bbox=dict(boxstyle='round,pad=0.25', fc=GREY, ec='none'))
    save(fig, 'FigureS1_patient_level', main=False)


def figS2():
    start('Supplementary Figure 2')
    g = tsv('analysis/v2/mdx_genotype.tsv')
    fig, ax = plt.subplots(figsize=(4.6, 3.1))
    fig.subplots_adjust(left=0.13, right=0.97, bottom=0.15, top=0.84)
    regs = ['Control', 'miR-133b-/-', 'mdx', 'mdx/miR-133b-/-']
    g['x'] = g.registered.map({r: i for i, r in enumerate(regs)})
    g = g.sort_values(['x', 'run'])
    g['pos'] = g.x + (g.groupby('x').cumcount() - 1.5) * 0.2
    ax.bar(g.pos, g['C'], width=0.17, color=BLUE, label='C (wild type)')
    ax.bar(g.pos, -g['T'], width=0.17, color=ORANGE, label='T (mdx, nonsense)')
    zero(ax, vertical=False, color=INK2)
    for r in g.itertuples():
        if r.C + r.T == 0:
            ax.text(r.pos, 0.6, 'no\nreads', fontsize=4.8, ha='center', va='bottom', color=INK2)
    ax.set_xticks(range(4))
    ax.set_xticklabels([r.replace('mdx', '$\\mathit{mdx}$').replace('miR-133b-/-', 'miR-133b$^{-/-}$') for r in regs])
    ax.set_xlabel('Genotype registered in GEO (GSE156267)')
    ax.set_ylabel('Reads at the mdx site (' + gene('Dmd') + ' exon 23)')
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f'{abs(int(v))}'))
    ax.legend(loc='upper right', fontsize=5.8)
    panel(ax, '', 'Reads at the mdx mutation site by registered genotype', 'post hoc')
    save(fig, 'FigureS2_mdx_reads', main=False)


def figS3():
    start('Supplementary Figure 3')
    s = tsv('analysis/p4/real/qc/GSE43698_sex_call.tsv')
    sg = tsv('analysis/p4/real/qc/sex_genes.tsv')
    sg = sg[sg.dataset == 'GSE43698'].pivot_table(index='sample', columns='gene', values='value')
    s['XIST'] = s.gsm.map(sg.XIST)
    s['Y'] = s.gsm.map(sg[['RPS4Y1', 'DDX3Y', 'KDM5D', 'UTY', 'EIF1AY']].mean(1))
    fig, ax = plt.subplots(figsize=(4.8, 3.5))
    fig.subplots_adjust(left=0.12, right=0.62, bottom=0.14, top=0.86)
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
        ax.annotate(str(i + 1), (r.Y, r.XIST), xytext=off, textcoords='offset points', fontsize=5.6, va='center', fontweight='bold',
                    arrowprops=dict(arrowstyle='-', color=GREY, lw=0.4, shrinkA=0, shrinkB=3) if i in (2, 4) else None)
        grp = r.group.split(' (')[0].replace('Muscular Dystrophy', 'MD').replace(' deficiency', '')
        lines.append(f'{i + 1}  {r.gsm}, {grp}\n    registered {r.sex_registered}')
    ax.text(1.04, 0.62, 'Registered sex disagrees\nwith expression:\n\n' + '\n'.join(lines), transform=ax.transAxes, fontsize=5.3, va='top', linespacing=1.25)
    xx = np.array([5.5, 10.5])
    ax.plot(xx, xx + 0.94, color=INK2, lw=0.6, ls='--')
    ax.set_xlabel('Mean of five Y-linked genes (log2 intensity)')
    ax.set_ylabel(gene('XIST') + ' (log2 intensity)')
    h = ax.get_legend_handles_labels()[0] + [Line2D([], [], marker='D', ls='', mfc='white', mec=INK2, ms=4.5, label='registered sex disagrees'),
                                             Line2D([], [], color=INK2, lw=0.6, ls='--', label='cut-off (score 0.94)')]
    ax.legend(handles=h, loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize=5.4)
    panel(ax, '', 'GSE43698: sex genes and registered sex', 'quality control')
    save(fig, 'FigureS3_GSE43698_sex', main=False)


def figS4():
    start('Supplementary Figure 4')
    rows = sensitivity_grid()
    fig = plt.figure(figsize=(W, 6.6))
    ax = fig.add_axes([0.42, 0.03, 0.57, 0.83])
    draw_grid(ax, rows, fs=5.6)
    grid_legend(ax, loc='upper left', bbox_to_anchor=(0.012, 0.82), bbox_transform=fig.transFigure, ncol=1)
    fig.text(0.012, 0.955, 'All registered sensitivity analyses', fontsize=8, fontweight='bold')
    fig.text(0.012, 0.982, 'PRE-SPECIFIED (SENSITIVITY)', fontsize=5.0, color='white', bbox=dict(boxstyle='round,pad=0.25', fc=INK2, ec='none'))
    fig.text(0.012, 0.935, 'Numbers as in the preregistration; a, b, c: variants of one\nregistered analysis. Analyses 6 and 12 are reported with\nthe main results and the gene-set analysis; 11 does not\napply to the real data. 7: GSM8425985, named in the\nregistration, is not in the contrast behind the component;\nits exclusion is in the Dele1 interaction analysis.', fontsize=5.4, color=INK2, va='top')
    save(fig, 'FigureS4_sensitivity_all', main=False)


def all_rows(E1):
    order = [d for c, _ in CLASSES for d in dict.fromkeys(E1[E1.cls == c].dataset)]
    cls = E1.drop_duplicates('dataset').set_index('dataset').cls.reindex(order).values
    return order, cls


def figS5():
    start('Supplementary Figure 5')
    E1 = tsv(f'{EX}/E1_gene_set_fits.tsv')
    order, cls = all_rows(E1)
    sets = [s for s in dict.fromkeys(E1.gene_set) if s != 'All genes']
    M = E1.pivot(index='dataset', columns='gene_set', values='slope').reindex(index=order, columns=sets)
    nG = E1.groupby('gene_set').n_genes.max()
    fig = plt.figure(figsize=(4.9, 7.2))
    ax = fig.add_axes([0.42, 0.09, 0.47, 0.74])
    im = heat(ax, M, 1.5)
    ax.set_xticklabels([f'{SET_SHORT[s]} ({nG[s]:,})' for s in sets], rotation=40, ha='left', fontsize=5.6)
    ax.xaxis.tick_top()
    ax.set_yticklabels([short(d) for d in order], fontsize=5.4)
    group_lines(ax, cls)
    cax = fig.add_axes([0.42, 0.065, 0.47, 0.008])
    cb = fig.colorbar(im, cax=cax, orientation='horizontal')
    cb.set_label(f'Slope of the effect on the loading c̃ within the set;\ncolour scale ends at ±1.5 ({int((M.abs() > 1.5).sum().sum())} cells beyond), numbers give the value.', fontsize=5.4)
    cb.ax.tick_params(labelsize=5.2, length=2)
    cb.outline.set_visible(False)
    fig.text(0.015, 0.955, 'Fit within gene sets, all contrasts', fontsize=8, fontweight='bold')
    fig.text(0.015, 0.98, 'EXPLORATORY', fontsize=5.0, color='white', bbox=dict(boxstyle='round,pad=0.25', fc=GREY, ec='none'))
    save(fig, 'FigureS5_gene_sets_all', main=False)


S6ROWS = [('GSE273310', 'Chchd10 GSE273310', 'm'), ('GSE224780', 'Cox10 GSE224780', 'm'), ('GSE199201', 'Twinkle GSE199201', 'm'), ('GSE18119', 'Twinkle GSE18119 (array)', 'm'),
          ('PRJEB73353', 'Twinkle PRJEB73353 (sensitivity 17)', 'm'), ('CRA022003', 'Polg (muscle) CRA022003', 'm'), ('GSE21189', 'Polg GSE21189 (array)', 'm'), None,
          ('GSE156267_regrouped', 'mdx GSE156267', 'm'), ('GSE217928', 'denervation GSE217928', 'm'), ('GSE330085', 'C26 GSE330085', 'm'), None,
          ('GSE43698_mito', 'GSE43698 mito vs control', 'h'), ('GSE129811_0m', 'GSE129811', 'h'), ('GSE18715', 'GSE18715 (POLG)', 'h'), ('GSE1462', 'GSE1462', 'h'), ('GSE42986_muscle', 'GSE42986', 'h'), None,
          ('GSE43698_internal', 'GSE43698 mito vs dystrophy', 'h'), None,
          ('GSE43698_dystrophy', 'GSE43698 dystrophies vs control', 'h'), ('GSE6011_DMD', 'GSE6011 DMD', 'h'), ('GSE38417_DMD', 'GSE38417 DMD', 'h'), ('GSE109178_DMD', 'GSE109178 DMD', 'h'),
          ('GSE115650_FSHD', 'GSE115650 FSHD', 'h'), ('GSE184951_DM1', 'GSE184951 DM1', 'h'), ('GSE201255_CDM', 'GSE201255 congenital DM', 'h'), ('GSE201255_DM1', 'GSE201255 DM1', 'h'), ('GSE202745_LGMD', 'GSE202745 LGMD-R12', 'h'), None,
          ('GSE132234_3inhibitors', 'Myotubes, 3 inhibitors', 'm'), ('GSE132234_piericidin', 'Myotubes, piericidin', 'm'), ('GSE132234_antimycin', 'Myotubes, antimycin', 'm'), ('GSE132234_oligomycin', 'Myotubes, oligomycin', 'm'),
          ('GSE221210_steady', 'Exercise training GSE221210', 'm')]


def figS6():
    start('Supplementary Figure 6')
    I = tsv(f'{R4}/indicator_genes.tsv')
    I['sig'] = (I.lower > 0) | (I.upper < 0)
    IND = ['Fgf21', 'Gdf15', 'Atf4', 'Atf5', 'Ddit3', 'Asns', 'Psat1', 'Phgdh', 'Mthfd2', 'Shmt2', 'Trib3']
    rr = [r for r in S6ROWS if r]
    Mi = I.pivot(index='dataset', columns='gene', values='log2_diff').reindex(index=[r[0] for r in rr], columns=IND)
    S = I.pivot(index='dataset', columns='gene', values='sig').reindex(index=Mi.index, columns=IND).fillna(False)
    fig = plt.figure(figsize=(5.6, 7.6))
    ax = fig.add_axes([0.37, 0.085, 0.61, 0.80])
    im = heat(ax, Mi, 4, fmt='{:+.1f}', star=S, fs=4.6)
    ax.set_xticklabels([g.upper() for g in IND], rotation=40, ha='left', fontsize=5.8, fontstyle='italic')
    ax.xaxis.tick_top()
    ax.set_yticklabels([r[1] for r in rr], fontsize=5.4)
    k = 0
    for r in S6ROWS:
        if r is None:
            ax.axhline(k - 0.5, color=INK2, lw=0.7)
        else:
            k += 1
    cax = fig.add_axes([0.37, 0.062, 0.61, 0.008])
    cb = fig.colorbar(im, cax=cax, orientation='horizontal')
    cb.set_label('log2 difference, disease or model vs control; colour scale ends at ±4, numbers give\nthe value.  * 95% interval excludes 0;  · not tested', fontsize=5.4)
    cb.ax.tick_params(labelsize=5.2, length=2)
    cb.outline.set_visible(False)
    fig.text(0.015, 0.957, 'Eleven registered indicator genes, all contrasts', fontsize=8, fontweight='bold')
    fig.text(0.015, 0.981, 'SECONDARY (DESCRIPTIVE)', fontsize=5.0, color='white', bbox=dict(boxstyle='round,pad=0.25', fc=GREY, ec='none'))
    save(fig, 'FigureS6_indicator_genes_all', main=False)


def figS7():
    start('Supplementary Figure 7')
    E6 = tsv(f'{EX}/E6_oxphos_direction.tsv')
    E1 = tsv(f'{EX}/E1_gene_set_fits.tsv')
    order, cls = all_rows(E1)
    sty = lambda d: BLUE if ('mito' in d and 'dystrophy' not in d) else ORANGE if ('dystrophy' in d or 'non-primary' in d) else AQUA
    fig = plt.figure(figsize=(5.4, 6.6))
    ax = fig.add_axes([0.40, 0.08, 0.58, 0.80])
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
    ax.set_yticklabels([short(d) for d in order], fontsize=5.4)
    ax.set_ylim(len(order) - 0.4, -0.6)
    ax.set_xlabel('Median log2 difference of the gene set')
    fig.legend(handles=[Line2D([], [], marker='o', color=INK2, ms=4, lw=1.1, label='OXPHOS'), Line2D([], [], marker='D', color=INK2, mfc='white', ms=3.6, lw=1.1, label='Mitochondrial translation'),
                        Patch(fc=BLUE, label='mitochondrial disease or model'), Patch(fc=ORANGE, label='non-primary disease or model'), Patch(fc=AQUA, label='myotubes / exercise')],
               loc='upper left', bbox_to_anchor=(0.01, 0.945), fontsize=5.4, ncol=3, columnspacing=1.0)
    fig.text(0.015, 0.957, 'Direction of OXPHOS and mitochondrial-translation genes, all contrasts', fontsize=8, fontweight='bold')
    fig.text(0.015, 0.981, 'EXPLORATORY', fontsize=5.0, color='white', bbox=dict(boxstyle='round,pad=0.25', fc=GREY, ec='none'))
    save(fig, 'FigureS7_oxphos_all', main=False)


if __name__ == '__main__':
    for f in (figS1, figS2, figS3, figS4, figS5, figS6, figS7):
        f()
    write_sources('supplementary figures')
