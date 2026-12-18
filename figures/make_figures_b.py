# Figures 4, 5 and 6 (executed by make_figures.py; shares its namespace)
R16 = ROWS16
HUMAN_IND = ['FGF21', 'GDF15', 'ATF4', 'ATF5', 'DDIT3', 'ASNS', 'PSAT1', 'PHGDH', 'MTHFD2', 'SHMT2', 'TRIB3']


def group_names_right(ax, groups, x=1.03, fs=5.2):
    """Group headings to the right of a heat map with one row per dataset."""
    g = np.asarray(groups)
    for k in dict.fromkeys(g):
        i = np.where(g == k)[0]
        ax.text(x, i.mean(), GROUPS5[k].replace(' ', '\n'), transform=ax.get_yaxis_transform(), fontsize=fs, va='center', ha='left',
                color=INK2, linespacing=1.1)


# ====================================================================================================== Figure 4
F4ROW = {'mdx (GSE156267, regrouped)': 'mdx (GSE156267)', 'Common component c-hat': 'Common component ĉ\n(mean effect of the four groups)', 'Injury component n-hat': 'Injury component n̂',
         'Mean of the four groups': 'Mean correlation of the four groups'}
F4FRAME = ('Common component c-hat', 'mdx (GSE156267, regrouped)', 'Injury component n-hat')   # rows compared with the three patient cohorts (post hoc item 9)
F4COL = lambda c: (c.replace(' (TK2, mtDNA deletion)', '').replace(' (TWNK, mtDNA deletion)', '').replace(' (POLG)', '').replace(' (extra)', '')
                   .replace('GSE43698 dystrophies', 'GSE43698 dys.').replace(' (DMD)', ' DMD').replace('Myotubes, 3 inhibitors', 'Myotubes').replace('Exercise training', 'Exercise'))


def fig4():
    """Direct similarity (Pearson correlation of effects, no regression); post hoc analysis, values read from
    analysis/posthoc/02_direct_similarity.tsv (Supplementary Figure 9 until revision 2; same data, same colour scale)."""
    start('Figure 4')
    R = tsv('analysis/posthoc/02_direct_similarity.tsv')
    T = R[(R.block == 'table') & (R.statistic == 'pearson')]
    rows, cols = list(dict.fromkeys(T.row)), list(dict.fromkeys(T.column))
    fig = plt.figure(figsize=(W, 4.6))
    pos = [(0.215, 'a', 'All analysis genes measured in the cohort', 'all genes'), (0.595, 'b', 'Stress-response core', 'stress-response core (Quiros, 36)')]
    for x0, letter, ttl, sc in pos:
        ax = fig.add_axes([x0, 0.13, 0.36, 0.61])
        d = T[T.scope == sc]
        pv = lambda v: d.pivot(index='row', columns='column', values=v).reindex(index=rows, columns=cols)
        M, lo, hi = pv('value'), pv('lower'), pv('upper')
        heat(ax, M, 0.8, star=(lo > 0) | (hi < 0), fs=4.4)
        ax.set_xticklabels([F4COL(c) for c in cols], rotation=45, ha='left', fontsize=5.2)
        ax.xaxis.tick_top()
        ax.set_yticklabels([F4ROW.get(r, r) for r in rows] if letter == 'a' else [], fontsize=5.6)
        for y in (5.5, 7.5, 10.5):
            ax.axhline(y, color=INK2, lw=0.7)
        for x in (2.5, 4.5, 8.5):
            ax.axvline(x, color=INK2, lw=0.7)
        ng = d.groupby('column').n_genes.agg(['min', 'max']).reindex(cols)      # genes compared in each column (same for every row)
        assert (ng['min'] == ng['max']).all()
        for j, n in enumerate(ng['max']):
            ax.text(j, len(rows) - 0.38, str(int(n)), ha='center', va='top', fontsize=3.9, color=INK2)
        if letter == 'a':                                                       # the row of numbers under each panel: genes compared in that column
            ax.text(-0.62, len(rows) - 0.38, 'genes compared (both panels)', ha='right', va='top', fontsize=4.6, color=INK2)
        for x1, x2, lab in ((0, 2, 'patients'), (3, 4, 'extra'), (5, 8, 'dystrophy'), (9, 10, 'controls')):
            ax.text((x1 + x2) / 2, len(rows) + 0.25, lab, ha='center', va='top', fontsize=5.2, color=INK2)
        fr = sorted(rows.index(r) for r in F4FRAME)                             # thin frames: patient columns x the three rows
        runs = [[fr[0]]]
        for i in fr[1:]:
            runs[-1].append(i) if i == runs[-1][-1] + 1 else runs.append([i])
        for run in runs:
            ax.add_patch(plt.Rectangle((-0.5, run[0] - 0.5), 3, len(run), fill=False, ec=INK, lw=0.8, zorder=6, clip_on=False))
        tx = 0.012 if letter == 'a' else x0
        fig.text(tx, 0.936, f'{letter}  {ttl}', fontsize=8, fontweight='bold')
        fig.text(tx + 0.002, 0.965, 'POST HOC', fontsize=5.0, color='white', bbox=dict(boxstyle='round,pad=0.25', fc=GREY, ec='none'))
    cax = fig.add_axes([0.215, 0.05, 0.25, 0.014])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(-0.8, 0.8), cmap=DIV), cax=cax, orientation='horizontal')
    cb.ax.tick_params(labelsize=5.2, length=2)
    cb.outline.set_visible(False)
    fig.text(0.49, 0.057, 'Pearson correlation of effects (no regression).  * 95% resampling interval excludes 0', fontsize=5.4, va='center')
    save(fig, 'Figure4_direct_similarity')


def fig5():
    start('Figure 5')
    H = 7.7
    fig = plt.figure(figsize=(W, H))
    # a: eleven registered indicator genes, 16 rows
    I = tsv(f'{R4}/indicator_genes.tsv')
    I['sig'] = (I.lower > 0) | (I.upper < 0)
    IND = [g.capitalize() for g in HUMAN_IND]
    Mi = I.pivot(index='dataset', columns='gene', values='log2_diff').reindex(index=R16.tag, columns=IND)
    S = I.pivot(index='dataset', columns='gene', values='sig').reindex(index=R16.tag, columns=IND).fillna(False)
    ax = fig.add_axes([0.235, 0.47, 0.40, 0.39])
    im = heat(ax, Mi, 4, fmt='{:+.1f}', star=S, fs=4.7)
    ax.set_xticklabels(HUMAN_IND, rotation=40, ha='left', fontsize=5.6, fontstyle='italic')
    ax.xaxis.tick_top()
    ax.set_yticklabels(R16.label, fontsize=5.6)
    group_lines(ax, R16.group)
    cax = fig.add_axes([0.235, 0.449, 0.40, 0.009])
    cb = fig.colorbar(im, cax=cax, orientation='horizontal')
    cb.set_label('log2 difference, disease or model vs control; colour scale ends at ±4,\n'
                 'numbers give the value.  * 95% interval excludes 0;  · not tested', fontsize=5.2)
    cb.ax.tick_params(labelsize=5.2, length=2)
    cb.outline.set_visible(False)
    fig.text(0.012, 0.955, 'a  Eleven registered indicator genes', fontsize=8, fontweight='bold')
    fig.text(0.014, 0.981, 'SECONDARY (DESCRIPTIVE)', fontsize=5.0, color='white', bbox=dict(boxstyle='round,pad=0.25', fc=GREY, ec='none'))
    # b: slope within gene sets, same 16 rows
    E1 = tsv(f'{EX}/E1_gene_set_fits.tsv')
    sets = [s for s in dict.fromkeys(E1.gene_set) if s != 'All genes']
    M = E1.pivot(index='dataset', columns='gene_set', values='slope').reindex(index=R16.elabel, columns=sets)
    nG = E1.groupby('gene_set').n_genes.max()
    ax = fig.add_axes([0.655, 0.47, 0.235, 0.39])
    im = heat(ax, M, 1.5, fs=4.7)
    ax.set_xticklabels([f'{SET_SHORT[s]} ({count(nG[s])})' for s in sets], rotation=40, ha='left', fontsize=5.4)
    ax.xaxis.tick_top()
    ax.set_yticklabels([])
    group_lines(ax, R16.group)
    group_names_right(ax, R16.group)
    nbeyond = int((M.abs() > 1.5).sum().sum())
    cax = fig.add_axes([0.655, 0.449, 0.235, 0.009])
    cb = fig.colorbar(im, cax=cax, orientation='horizontal')
    cb.set_label(f'Slope of the effect on the loading c̃ within\nthe set; colour scale ends at ±1.5 ({nbeyond} cells\nbeyond), numbers give the value.', fontsize=5.2)
    cb.ax.tick_params(labelsize=5.2, length=2)
    cb.outline.set_visible(False)
    fig.text(0.655, 0.955, 'b  Fit within gene sets', fontsize=8, fontweight='bold')
    fig.text(0.655, 0.981, 'EXPLORATORY', fontsize=5.0, color='white', bbox=dict(boxstyle='round,pad=0.25', fc=GREY, ec='none'))
    # c: loading against the effect in patients, three cohorts; common legend outside the frames
    comp = tsv(f'{R4}/components.tsv').set_index('ens')
    c, sym = comp.c_tilde, comp.symbol
    ms = tsv('analysis/genes/modules.tsv')
    ens = lambda p: set(ms[ms.gene_set.str.startswith(p)].gene_id.str.split('.').str[0])
    isr, ox = ens('Quirós'), ens('OXPHOS')
    w = 0.288
    for i, t in enumerate(('GSE43698_mito', 'GSE129811_0m', 'GSE18715')):
        ax = fig.add_axes([0.075 + i * (w + 0.022), 0.065, w, 0.255])
        f = tsv(f'analysis/p4/real/effects/{t}/fit.tsv').set_index('ens').effect
        g = c.index.intersection(f.index)
        x, y = c[g], f[g]
        a, o = g.isin(list(isr)), g.isin(list(ox))
        ax.scatter(x[~a & ~o], y[~a & ~o], s=1.5, color='#c9c8c2', linewidth=0, rasterized=True)
        ax.scatter(x[o], y[o], s=5, color=BLUE, linewidth=0)
        ax.scatter(x[a], y[a], s=10, color=ORANGE, edgecolor='white', linewidth=0.3, zorder=3)
        for gname in ('Gdf15', 'Fgf21', 'Trib3'):
            e = sym[sym == gname].index
            if len(e) and e[0] in g:
                ax.annotate(gname.upper(), (x[e[0]], y[e[0]]), xytext=(-3, 4), textcoords='offset points', fontsize=5, ha='right', fontstyle='italic')
        zero(ax)
        zero(ax, vertical=False)
        ax.set_xlim(-2.6, 3.7)
        ax.set_ylim(-4.2, 7.4)
        if i == 1:                                                              # one label for the three panels (it does not fit under each)
            ax.set_xlabel('Mouse loading c̃ (ĉ minus the part explained by n̂)')
        ax.text(0.03, 0.97, f'{TARGET_EN[t]}\n{count(len(g))} genes, r with c̃ = ' + num(f'{np.corrcoef(x, y)[0, 1]:.2f}') + f'\nstress response {a.sum()}, OXPHOS {o.sum()}',
                transform=ax.transAxes, va='top', fontsize=5.5, bbox=dict(fc='white', ec='none', pad=1.5, alpha=0.9), zorder=5, linespacing=1.2)
        if i == 0:
            ax.set_ylabel('Human log2 difference (patients vs controls)')
        else:
            ax.set_yticklabels([])
    fig.text(0.012, 0.365, 'c  Mouse loading against the effect in patients', fontsize=8, fontweight='bold')
    fig.text(0.014, 0.388, 'EXPLORATORY', fontsize=5.0, color='white', bbox=dict(boxstyle='round,pad=0.25', fc=GREY, ec='none'))
    fig.legend(handles=[Line2D([], [], marker='o', ls='', color=ORANGE, ms=4, label='Mito. stress response (Quirós 2017)'),
                        Line2D([], [], marker='o', ls='', color=BLUE, ms=3, label='OXPHOS (MitoCarta3.0)'),
                        Line2D([], [], marker='o', ls='', color='#c9c8c2', ms=2, label='other genes')],
               loc='lower right', bbox_to_anchor=(0.985, 0.332), ncol=3, fontsize=5.6, handletextpad=0.1, columnspacing=1.2)
    save(fig, 'Figure5_indicators_gene_sets')


def sty(d):
    col = BLUE if ('mito' in d and 'dystrophy' not in d) else ORANGE if ('dystrophy' in d or 'non-primary' in d) else AQUA
    return col, ('s' if d.startswith('Human') else 'o' if d.startswith('Mouse') else '^')


def fig6():
    start('Figure 6')
    fig = plt.figure(figsize=(W, 7.3))
    E = tsv(f'{EX}/E2_coefficients.tsv')
    E = E[~E.dataset.str.startswith(('Myotubes: p', 'Myotubes: a', 'Myotubes: o'))]
    cr = tsv(f'{EX}/E2_coefficient_correlations.tsv').set_index('subset')
    noint = ~(np.isfinite(E.pi_c_lo) & np.isfinite(E.pi_c_hi))
    # a: the two coefficients
    ax = fig.add_axes([0.08, 0.525, 0.40, 0.415])
    ax.plot([-2.2, 3.9], [2.2, -3.9], color=INK2, lw=0.7, ls='--', zorder=0)
    ax.text(3.35, -3.05, 'slope −1', fontsize=5.4, color=INK2, rotation=-42, ha='center', va='center')
    for r, ni in zip(E.itertuples(), noint):
        c, m = sty(r.dataset)
        ax.plot([r.pi_n_lo, r.pi_n_hi], [r.pi_c] * 2, color=c, lw=0.5, alpha=0.6)
        if ni:
            ax.scatter([r.pi_n], [r.pi_c], s=26, marker='X', facecolor='white', edgecolor=c, linewidth=0.9, zorder=4)
        else:
            ax.plot([r.pi_n] * 2, [r.pi_c_lo, r.pi_c_hi], color=c, lw=0.5, alpha=0.6)
            ax.scatter([r.pi_n], [r.pi_c], s=22, marker=m, color=c, edgecolor='white', linewidth=0.6, zorder=3)
    lab = {'Exercise training: GSE221210': ('Exercise', (-1.25, 0.15)), 'Myotubes: 3 inhibitors pooled': ('Myotubes', (-1.25, 0.85)),
           'Human dystrophy: GSE109178 DMD': ('DMD GSE109178', (1.95, -0.3)), 'Mouse non-primary: denervation GSE217928': ('denervation', (3.0, -1.2)),
           'Mouse non-primary: mdx (regrouped) GSE156267': ('mdx', (1.45, -1.9)), 'Mouse mito (leave-one-out): Cox10 GSE224780': ('Cox10', (1.25, 1.6)),
           'Mouse mito (leave-one-out): Chchd10 GSE273310': ('Chchd10', (-1.2, 1.55))}
    for r in E.itertuples():
        if r.dataset in lab:
            t, (tx, ty) = lab[r.dataset]
            ax.annotate(t, (r.pi_n, r.pi_c), xytext=(tx, ty), textcoords='data', fontsize=5.3, ha='center', va='center',
                        arrowprops=dict(arrowstyle='-', color=GREY, lw=0.4, shrinkA=1, shrinkB=3))
    zero(ax)
    zero(ax, vertical=False)
    ax.set_xlim(-1.8, 4.0)
    ax.set_ylim(-3.9, 2.3)
    ax.set_xlabel('Coefficient of the non-specific injury component, π$_n$')
    ax.set_ylabel('Coefficient of the common component, π$_c$')
    k = 'held-out targets only (human, myotubes pooled, exercise)'
    ax.text(0.985, 0.985, f'held-out contrasts (n = {int(cr.n[k])}): r = ' + num(f'{cr.pearson_pc_pn[k]:.2f}') + '\n' +
            f'all contrasts (n = {int(cr.n["all independent contrasts"])}): r = ' + num(f'{cr.pearson_pc_pn["all independent contrasts"]:.2f}'),
            transform=ax.transAxes, ha='right', va='top', fontsize=5.6)
    hs = [Line2D([], [], marker='o', ls='', color=GREY, ms=4, label='mouse'), Line2D([], [], marker='s', ls='', color=GREY, ms=4, label='human'),
          Line2D([], [], marker='^', ls='', color=AQUA, ms=4, label='myotubes / exercise'), Patch(fc=BLUE, label='mitochondrial disease or model'),
          Patch(fc=ORANGE, label='injury model or non-mitochondrial\nmuscle disease'),
          Line2D([], [], marker='X', ls='', mfc='white', mec=ORANGE, ms=4.5, label=f'no interval for π$_c$ ({", ".join(d.split(": ")[1] for d in E.dataset[noint])})')]
    ax.legend(handles=hs, loc='lower left', fontsize=5.2, handlelength=1, borderaxespad=0.2)
    panel(ax, 'a', 'The two coefficients move together', 'exploratory')
    # b: two-component against one-component coefficient
    ax = fig.add_axes([0.585, 0.525, 0.40, 0.415])
    ax.plot([-2, 2.3], [-2, 2.3], color=INK2, lw=0.7, ls='--', zorder=0)
    for r, ni in zip(E.itertuples(), noint):
        c, m = sty(r.dataset)
        ax.plot([r.one_lo, r.one_hi], [r.pi_c] * 2, color=c, lw=0.5, alpha=0.6)
        if ni:
            ax.scatter([r.one_component], [r.pi_c], s=26, marker='X', facecolor='white', edgecolor=c, linewidth=0.9, zorder=4)
        else:
            ax.scatter([r.one_component], [r.pi_c], s=22, marker=m, color=c, edgecolor='white', linewidth=0.6, zorder=3)
        if r.dataset in lab and not r.dataset.startswith(('Exercise', 'Myotubes')):
            ax.annotate(lab[r.dataset][0], (r.one_component, r.pi_c), xytext=(4, 4), textcoords='offset points', fontsize=5.3)
        if r.dataset.startswith('Exercise'):                                    # label and leader line as in panel a; both values read from the table
            ax.annotate('Exercise (one-component ' + num(f'{r.one_component:.2f}') + ',\ntwo-component ' + num(f'{r.pi_c:.2f}') + ')', (r.one_component, r.pi_c), xytext=(0.05, 1.90),
                        textcoords='data', fontsize=5.3, ha='left', va='center', linespacing=1.15,   # two lines, clear of the dashed line; the leader line ends on the triangle
                        arrowprops=dict(arrowstyle='-', color=GREY, lw=0.4, shrinkA=1, shrinkB=0, relpos=(0.12, 0)))
    zero(ax)
    zero(ax, vertical=False)
    ax.set_xlim(-0.6, 2.4)
    ax.set_ylim(-3.9, 2.3)
    ax.set_xlabel('One-component coefficient (regression on ĉ only)')
    ax.set_ylabel('Two-component coefficient, π$_c$')
    ax.text(1.75, 1.45, 'equal', fontsize=5.4, color=INK2, rotation=40)
    panel(ax, 'b', 'Two-component against one-component coefficient', 'exploratory')
    # c: OXPHOS and mitochondrial translation, 16 rows, group headings above
    E6 = tsv(f'{EX}/E6_oxphos_direction.tsv')
    ax = fig.add_axes([0.065, 0.085, 0.923, 0.27])
    x = np.arange(len(R16))
    for off, name, mk, fill in ((-0.17, 'OXPHOS (MitoCarta3.0)', 'o', True), (0.17, 'Mitochondrial translation (MitoCarta3.0)', 'D', False)):
        d = E6[E6.gene_set == name].set_index('dataset').reindex(R16.elabel)
        for xi, g, r in zip(x, R16.group, d.itertuples()):
            c = GROUP_COL[g]
            ax.plot([xi + off] * 2, [r.lo, r.hi], color=c, lw=1.1)
            ax.scatter([xi + off], [r.median_log2FC], s=20 if fill else 16, marker=mk, facecolor=c if fill else 'white',
                       edgecolor='white' if fill else c, linewidth=0.6 if fill else 1.0, zorder=3)
    group_lines(ax, R16.group, horizontal=False, color=GRID)
    g = R16.group.values
    for k in dict.fromkeys(g):
        i = np.where(g == k)[0]
        ax.text(i.mean(), 1.03, GROUPS5[k], transform=ax.get_xaxis_transform(), fontsize=5.8, ha='center', va='bottom', fontweight='bold', color=GROUP_COL[k])
    zero(ax, vertical=False)
    ax.set_xticks(x)
    ax.set_xticklabels(R16.label2, fontsize=4.6, linespacing=1.15)
    ax.tick_params(axis='x', length=0, pad=3)
    ax.set_ylabel('Median log2 difference of the gene set', labelpad=0.5)
    ax.set_xlim(-0.6, len(R16) - 0.4)
    fig.legend(handles=[Line2D([], [], marker='o', color=INK2, ms=4, lw=1.1, label='OXPHOS'),
                        Line2D([], [], marker='D', color=INK2, mfc='white', ms=3.6, lw=1.1, label='Mitochondrial translation (median and interval)')],
               loc='lower right', bbox_to_anchor=(0.985, 0.405), fontsize=5.6, ncol=2, columnspacing=1.2)
    fig.text(0.012, 0.415, 'c  Direction of OXPHOS and mitochondrial-translation genes', fontsize=8, fontweight='bold')
    fig.text(0.014, 0.442, 'EXPLORATORY', fontsize=5.0, color='white', bbox=dict(boxstyle='round,pad=0.25', fc=GREY, ec='none'))
    save(fig, 'Figure6_two_coefficients_oxphos')


FIGS.update({'4': fig4, '5': fig5, '6': fig6})
FIGS = {k: FIGS[k] for k in ('1', '2', '3', '4', '5', '6', 'M1')}
