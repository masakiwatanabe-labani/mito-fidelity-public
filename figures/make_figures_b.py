# Figures 4-6 and supplementary figures (executed by make_figures.py)
def forest(ax, y, r, col, filled=True, lw=1.4, s=24, marker='o'):
    lo, hi = r['lower'], r['upper']; ax.plot([lo, hi], [y, y], color=col, lw=lw, solid_capstyle='butt'); ax.scatter([r['estimate']], [y], s=s, marker=marker, facecolor=col if filled else 'white', edgecolor='white' if filled else col, linewidth=0.7 if filled else 1.0, zorder=3)
READ_COL = {'supported': BLUE, 'met': BLUE, 'no effect of meaningful size': '#b9b8b2', 'inconclusive': '#f3e3a3', 'not met': ORANGE, '': 'white'}
def fig4():
    start('Figure 4'); fig = plt.figure(figsize=(7.2, 7.4)); gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.25], wspace=0.95, left=0.19, right=0.985, top=0.93, bottom=0.07)
    P = tsv(f'{R4}/predictions.tsv'); P = P[P.design == '2 成分（主）']; ax = fig.add_subplot(gs[0, 0])
    spec = [('2', 'P2  Human mitochondrial myopathy', '2', '2 の個別', '2（GSE18715 を除く。併記）'), ('3', 'P3  Mito vs dystrophy (GSE43698)', '3', None, None), ('5', 'P5  Human DMD (coefficient of n̂)', '5', '5 の個別', None), ('6', 'P6  Myotubes + inhibitors', '6', '6 の阻害剤ごと（併記）', None), ('7', 'P7  Exercise training', '7', None, None)]
    y = 0; yt, yl = [], []
    for pid, name, main, sub, extra in spec:
        r = P[P.prediction == main].iloc[0]; rd = reading_en(r.verdict); forest(ax, y, r, INK, s=34, lw=1.8, marker='D'); yt.append(y); yl.append(name); ax.text(-2.75, y + 0.33, rd, fontsize=5.8, va='center', ha='left', fontweight='bold', color=INK); y -= 1
        if extra is not None: r = P[P.prediction == extra].iloc[0]; forest(ax, y, r, INK2, filled=False, marker='D'); yt.append(y); yl.append('   without GSE18715'); y -= 1
        if sub is not None:
            for r in P[P.prediction == sub].itertuples():
                rr = dict(estimate=r.estimate, lower=max(r.lower, -9), upper=min(r.upper, 9)); forest(ax, y, rr, GREY, lw=1.0, s=14); yt.append(y); yl.append('   ' + TARGET_EN[r.datasets]); y -= 1
        y -= 0.6
    zero(ax); ax.axvline(0.3, color=ORANGE, lw=0.7, ls='--', zorder=0); ax.text(0.3, 0.75, '0.3', fontsize=5.6, color=ORANGE, ha='center'); ax.text(0, 0.75, '0', fontsize=5.6, color=INK2, ha='center')
    ax.set_yticks(yt); ax.set_yticklabels(yl, fontsize=6); [t.set_fontweight('bold') for t, l in zip(ax.get_yticklabels(), yl) if not l.startswith(' ')]; ax.set_xlim(-2.8, 2.0); ax.set_ylim(y + 0.9, 1.1); ax.set_xlabel('Coefficient (mouse mito mean = 1)')
    ax.legend(handles=[Line2D([], [], marker='D', color=INK, ms=4.5, lw=1.8, label='registered decision'), Line2D([], [], marker='D', color=INK2, mfc='white', ms=4, lw=1.4, label='registered companion estimate'), Line2D([], [], marker='o', color=GREY, ms=3.5, lw=1.0, label='single cohort / inhibitor (reported, no decision)')], loc='upper left', bbox_to_anchor=(-0.75, -0.055), fontsize=5.8)
    panel(ax, 'a', 'Five registered predictions', 'confirmatory')
    # b: sensitivity grid
    ax = fig.add_subplot(gs[0, 1]); A = tsv(f'{R4}/sensitivity_predictions.tsv'); A = A[(A.design == '2 成分（主）') & A.prediction.isin(['2', '3', '5', '6', '7'])]; one = tsv(f'{R4}/predictions.tsv'); one = one[(one.design != '2 成分（主）') & one.prediction.isin(['2', '3', '6', '7'])].assign(analysis='20  One-component design')
    rows = [(SENS_EN[a], A[A.analysis == a]) for a in dict.fromkeys(A.analysis)]; names = [r[0] for r in rows]; i20 = next(i for i, n in enumerate(names) if n.startswith('21')); rows.insert(i20, ('20  One-component design', one)); preds = ['2', '3', '5', '6', '7']
    for i, (name, d) in enumerate(rows):
        for j, p in enumerate(preds):
            x = d[d.prediction == p]
            if not len(x) or not np.isfinite(x.estimate.iloc[0]): ax.add_patch(plt.Rectangle((j, i), 1, 1, fc='white', ec=GRID, lw=0.4)); ax.text(j + 0.5, i + 0.5, '–', ha='center', va='center', fontsize=5.5, color=GREY); continue
            rd = reading_en(x.verdict.iloc[0]); ax.add_patch(plt.Rectangle((j, i), 1, 1, fc=READ_COL[rd], ec='white', lw=1.2)); ax.text(j + 0.5, i + 0.5, f'{x.estimate.iloc[0]:.2f}', ha='center', va='center', fontsize=5.6, color='white' if rd in ('supported', 'met', 'not met') else INK)
    ax.set_xlim(0, 5); ax.set_ylim(len(rows), 0); ax.set_xticks(np.arange(5) + 0.5); ax.set_xticklabels([f'P{p}' for p in preds]); ax.xaxis.tick_top(); ax.set_yticks(np.arange(len(rows)) + 0.5); ax.set_yticklabels([r[0] for r in rows], fontsize=5.6); ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]; ax.get_yticklabels()[0].set_fontweight('bold')
    ax.legend(handles=[Patch(fc=BLUE, label='supported (P2, P3) / met (P5–P7)'), Patch(fc='#b9b8b2', label='no effect of meaningful size'), Patch(fc='#f3e3a3', label='inconclusive'), Patch(fc=ORANGE, label='not met'), Patch(fc='white', ec=GRID, label='not affected by this analysis')], loc='upper left', bbox_to_anchor=(-0.55, -0.01), fontsize=5.8, ncol=2, handlelength=1.2, title='Reading by the registered rule (numbers: point estimates)', title_fontsize=5.8)
    ax.set_title('b  Registered sensitivity analyses', loc='left', pad=30, x=-0.75); ax.annotate('CONFIRMATORY (SENSITIVITY)', xy=(-0.75, 1), xycoords='axes fraction', xytext=(1, 19), textcoords='offset points', fontsize=5.2, color='white', bbox=dict(boxstyle='round,pad=0.25', fc=INK2, ec='none'))
    save(fig, 'Figure4_predictions_sensitivity')

def short(d): return d.replace('Human mito: ', '').replace('Human mito (extra): ', '').replace('Human internal contrast: ', '').replace('Human dystrophy: ', '').replace('Human non-primary: ', '').replace('Mouse mito (leave-one-out): ', '').replace('Mouse non-primary: ', '').replace('Exercise training: ', 'Exercise training ').replace(' (TK2 + mtDNA deletion vs control)', ' mito vs control').replace(' dystrophies vs control', ' dystrophy vs control')
CLASSES = [('mouse mito, leave-one-out', 'Mouse mitochondrial models'), ('mouse non-primary (used to build n-hat)', 'Mouse non-primary models'), ('human mito (prediction 2)', 'Human mitochondrial myopathy'), ('human mito (sensitivity 6)', 'Human mito, additional cohorts'), ('human internal contrast (prediction 3)', 'Human internal contrast'),
           ('human dystrophy', 'Human muscular dystrophy'), ('human other non-primary', 'Human other non-primary'), ('myotubes (prediction 6)', 'Myotubes + inhibitors'), ('exercise (prediction 7)', 'Exercise training')]
def heat(ax, M, vmax, fmt='{:.2f}', star=None, fs=5.0):
    im = ax.imshow(M.values, cmap=DIV, vmin=-vmax, vmax=vmax, aspect='auto')
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M.values[i, j]
            if np.isnan(v): ax.text(j, i, '·', ha='center', va='center', fontsize=fs, color=GREY); continue
            ax.text(j, i, fmt.format(v) + ('*' if star is not None and star.values[i, j] else ''), ha='center', va='center', fontsize=fs, color='white' if abs(v) > 0.62 * vmax else INK)
    ax.set_xticks(range(M.shape[1])); ax.set_yticks(range(M.shape[0])); ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]; ax.set_xticks(np.arange(-.5, M.shape[1]), minor=True); ax.set_yticks(np.arange(-.5, M.shape[0]), minor=True); ax.grid(which='minor', color='white', lw=0.8); ax.tick_params(which='minor', length=0); return im
def fig5():
    start('Figure 5'); fig = plt.figure(figsize=(7.2, 9.3)); gs = fig.add_gridspec(2, 2, height_ratios=[2.35, 1], width_ratios=[1, 1.35], hspace=0.2, wspace=0.75, left=0.22, right=0.985, top=0.9, bottom=0.05)
    E1 = tsv(f'{EX}/E1_gene_set_fits.tsv'); order = [d for c, _ in CLASSES for d in dict.fromkeys(E1[E1.cls == c].dataset)]; sets = [s for s in dict.fromkeys(E1.gene_set) if s != 'All genes']; M = E1.pivot(index='dataset', columns='gene_set', values='slope').reindex(index=order, columns=sets)
    ax = fig.add_subplot(gs[0, 0]); im = heat(ax, M, 1.5); nG = E1.groupby('gene_set').n_genes.max(); xl = {'ISRmt (Quiros 2017, 59)': 'Mito. stress response', 'DELE1-dependent (Lin 2024, union)': 'DELE1-dependent', 'OXPHOS (MitoCarta3.0)': 'OXPHOS', 'Mitochondrial translation (MitoCarta3.0)': 'Mito. translation', 'Amino-acid metabolism (Reactome R-HSA-71291)': 'Amino-acid metabolism', 'One-carbon metabolism (MitoCarta3.0)': 'One-carbon metabolism', 'Rest (in none of the six sets)': 'All other genes'}
    ax.set_xticklabels([f'{xl[s]} ({nG[s]:,})' for s in sets], rotation=40, ha='left', fontsize=5.6); ax.xaxis.tick_top(); ax.set_yticklabels([short(d) for d in order], fontsize=5.4)
    cls = E1.drop_duplicates('dataset').set_index('dataset').cls.reindex(order).values
    for i in range(1, len(order)):
        if cls[i] != cls[i - 1]: ax.axhline(i - 0.5, color=INK2, lw=0.7)
    cb = fig.colorbar(im, ax=ax, orientation='horizontal', fraction=0.025, pad=0.015, aspect=30); cb.set_label('Slope of the effect on the loading c̃ within the gene set (clipped at ±1.5)', fontsize=5.8); cb.ax.tick_params(labelsize=5.5, length=2); cb.outline.set_visible(False)
    ax.annotate('a  Gene-set-wise fit', xy=(0, 1), xycoords='axes fraction', xytext=(-95, 78), textcoords='offset points', fontsize=8, fontweight='bold'); ax.annotate('EXPLORATORY', xy=(0, 1), xycoords='axes fraction', xytext=(-95, 92), textcoords='offset points', fontsize=5.2, color='white', bbox=dict(boxstyle='round,pad=0.25', fc=GREY, ec='none'))
    # b: indicator genes (secondary analysis table)
    I = tsv(f'{R4}/indicator_genes.tsv'); IND = ['Fgf21', 'Gdf15', 'Atf4', 'Atf5', 'Ddit3', 'Asns', 'Psat1', 'Phgdh', 'Mthfd2', 'Shmt2', 'Trib3']
    rows = [('GSE273310', 'Chchd10 GSE273310'), ('GSE224780', 'Cox10 GSE224780'), ('GSE199201', 'Twinkle GSE199201'), ('GSE18119', 'Twinkle GSE18119 (array)'), ('CRA022003', 'Polg CRA022003'), ('GSE21189', 'Polg GSE21189 (array)'), None, ('GSE156267_regrouped', 'mdx GSE156267'), ('GSE217928', 'denervation GSE217928'), ('GSE330085', 'C26 GSE330085'), None,
            ('GSE43698_mito', 'GSE43698 mito vs control'), ('GSE129811_0m', 'GSE129811'), ('GSE18715', 'GSE18715 (POLG)'), ('GSE1462', 'GSE1462'), ('GSE42986_muscle', 'GSE42986'), None, ('GSE43698_internal', 'GSE43698 mito vs dystrophy'), None, ('GSE43698_dystrophy', 'GSE43698 dystrophy vs control'), ('GSE6011_DMD', 'GSE6011 DMD'), ('GSE38417_DMD', 'GSE38417 DMD'), ('GSE109178_DMD', 'GSE109178 DMD'),
            ('GSE115650_FSHD', 'GSE115650 FSHD'), ('GSE184951_DM1', 'GSE184951 DM1'), ('GSE201255_CDM', 'GSE201255 congenital DM'), ('GSE201255_DM1', 'GSE201255 DM1'), ('GSE202745_LGMD', 'GSE202745 LGMD-R12'), None, ('GSE132234_3inhibitors', 'Myotubes, 3 inhibitors'), ('GSE221210_steady', 'Exercise training GSE221210')]
    rr = [r for r in rows if r]; Mi = I.pivot(index='dataset', columns='gene', values='log2_diff').reindex(index=[r[0] for r in rr], columns=IND); sig = ((I.lower > 0) | (I.upper < 0)); S = I.assign(sig=sig).pivot(index='dataset', columns='gene', values='sig').reindex(index=Mi.index, columns=IND).fillna(False)
    ax = fig.add_subplot(gs[0, 1]); im = heat(ax, Mi, 4, fmt='{:+.1f}', star=S, fs=4.6); ax.set_xticklabels(IND, rotation=40, ha='left', fontsize=5.8, fontstyle='italic'); ax.xaxis.tick_top(); ax.set_yticklabels([r[1] for r in rr], fontsize=5.4)
    k = 0
    for r in rows:
        if r is None: ax.axhline(k - 0.5, color=INK2, lw=0.7)
        else: k += 1
    cb = fig.colorbar(im, ax=ax, orientation='horizontal', fraction=0.025, pad=0.015, aspect=30); cb.set_label('log2 difference, disease or model vs control (clipped at ±4)\n* 95% interval excludes 0;  · not tested', fontsize=5.8); cb.ax.tick_params(labelsize=5.5, length=2); cb.outline.set_visible(False)
    ax.annotate('b  Eleven registered indicator genes', xy=(0, 1), xycoords='axes fraction', xytext=(-105, 78), textcoords='offset points', fontsize=8, fontweight='bold'); ax.annotate('SECONDARY (DESCRIPTIVE)', xy=(0, 1), xycoords='axes fraction', xytext=(-105, 92), textcoords='offset points', fontsize=5.2, color='white', bbox=dict(boxstyle='round,pad=0.25', fc=GREY, ec='none'))
    # c: loading vs human effect, three cohorts
    sub = gs[1, :].subgridspec(1, 3, wspace=0.22); c = tsv(f'{R4}/components.tsv').set_index('ens').c_tilde; ms = tsv('analysis/genes/modules.tsv'); isr = set(ms[ms.gene_set.str.startswith('Quirós')].gene_id.str.split('.').str[0]); ox = set(ms[ms.gene_set.str.startswith('OXPHOS')].gene_id.str.split('.').str[0]); sym = tsv(f'{R4}/components.tsv').set_index('ens').symbol
    for i, t in enumerate(('GSE43698_mito', 'GSE129811_0m', 'GSE18715')):
        ax = fig.add_subplot(sub[0, i]); f = tsv(f'analysis/p4/real/effects/{t}/fit.tsv').set_index('ens').effect; g = c.index.intersection(f.index); x, y = c[g], f[g]; a = g.isin(list(isr)); o = g.isin(list(ox))
        ax.scatter(x[~a & ~o], y[~a & ~o], s=1.5, color='#c9c8c2', linewidth=0, rasterized=True); ax.scatter(x[o], y[o], s=5, color=AQUA, linewidth=0, label=f'OXPHOS ({o.sum()})'); ax.scatter(x[a], y[a], s=9, color=ORANGE, edgecolor='white', linewidth=0.3, label=f'Mito. stress response ({a.sum()})', zorder=3)
        for gname in ('Gdf15', 'Fgf21', 'Trib3'):
            e = sym[sym == gname].index
            if len(e) and e[0] in g: ax.annotate(gname.upper(), (x[e[0]], y[e[0]]), xytext=(-3, 2), textcoords='offset points', fontsize=5, ha='right', fontstyle='italic')
        zero(ax); zero(ax, vertical=False); ax.set_xlim(-2.6, 3.7); ax.set_ylim(-4.2, 7.4); ax.set_xlabel('Mouse loading c̃'); ax.text(0.03, 0.97, f'{TARGET_EN[t]}\n{len(g):,} genes, r = {np.corrcoef(x, y)[0, 1]:.2f}', transform=ax.transAxes, va='top', fontsize=5.8, bbox=dict(fc='white', ec='none', pad=1.5, alpha=0.9), zorder=5)
        if i == 0: ax.set_ylabel('Human log2 difference (patients vs controls)'); panel(ax, 'c', 'Mouse loading against the effect in patients', 'exploratory'); ax.legend(loc='lower right', fontsize=5.4, handletextpad=0.1, borderpad=0.1)
        else: ax.set_yticklabels([])
    save(fig, 'Figure5_gene_sets_indicators')

def fig6():
    start('Figure 6'); fig = plt.figure(figsize=(7.2, 7.6)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.25], hspace=0.42, wspace=0.3, left=0.085, right=0.985, top=0.94, bottom=0.06)
    E = tsv(f'{EX}/E2_coefficients.tsv'); E = E[~E.dataset.str.startswith(('Myotubes: p', 'Myotubes: a', 'Myotubes: o'))]; sty = lambda d: ((BLUE if ('mito' in d and 'dystrophy' not in d) else ORANGE if ('dystrophy' in d or 'non-primary' in d) else AQUA), ('s' if d.startswith('Human') else 'o' if d.startswith('Mouse') else '^'))
    cr = tsv(f'{EX}/E2_coefficient_correlations.tsv').set_index('subset')
    ax = fig.add_subplot(gs[0, 0]); ax.plot([-2.2, 3.9], [2.2, -3.9], color=INK2, lw=0.7, ls='--', zorder=0); ax.text(3.2, -3.0, 'slope −1', fontsize=5.6, color=INK2, rotation=-38, ha='center')
    for r in E.itertuples():
        c, m = sty(r.dataset); ax.plot([r.pi_n_lo, r.pi_n_hi], [r.pi_c] * 2, color=c, lw=0.5, alpha=0.6); ax.plot([r.pi_n] * 2, [max(r.pi_c_lo, -4), min(r.pi_c_hi, 4)], color=c, lw=0.5, alpha=0.6); ax.scatter([r.pi_n], [r.pi_c], s=22, marker=m, color=c, edgecolor='white', linewidth=0.6, zorder=3)
    lab = {'Exercise training: GSE221210': ('Exercise', (-6, -3)), 'Myotubes: 3 inhibitors pooled': ('Myotubes', (-6, 7)), 'Human dystrophy: GSE109178 DMD': ('DMD GSE109178', (5, 2)), 'Mouse non-primary: denervation GSE217928': ('denervation', (-4, 6)), 'Mouse non-primary: mdx (regrouped) GSE156267': ('mdx', (-5, -8)), 'Mouse mito (leave-one-out): Cox10 GSE224780': ('Cox10', (5, 3)), 'Mouse mito (leave-one-out): Chchd10 GSE273310': ('Chchd10', (5, 3))}
    for r in E.itertuples():
        if r.dataset in lab: t, off = lab[r.dataset]; ax.annotate(t, (r.pi_n, r.pi_c), xytext=off, textcoords='offset points', fontsize=5.4, ha='left' if off[0] > 0 else 'right')
    zero(ax); zero(ax, vertical=False); ax.set_xlim(-0.9, 4.0); ax.set_ylim(-3.9, 2.3); ax.set_xlabel('Coefficient of the non-specific injury component, π$_n$'); ax.set_ylabel('Coefficient of the common component, π$_c$')
    k = 'held-out targets only (human, myotubes pooled, exercise)'; ax.text(0.97, 0.97, f'held-out contrasts (n = {int(cr.n[k])}): r = {cr.pearson_pc_pn[k]:.2f}\nall contrasts (n = {int(cr.n["all independent contrasts"])}): r = {cr.pearson_pc_pn["all independent contrasts"]:.2f}', transform=ax.transAxes, ha='right', va='top', fontsize=5.8)
    hs = [Line2D([], [], marker='o', ls='', color=GREY, ms=4, label='mouse'), Line2D([], [], marker='s', ls='', color=GREY, ms=4, label='human'), Line2D([], [], marker='^', ls='', color=AQUA, ms=4, label='myotubes / exercise'), Patch(fc=BLUE, label='mitochondrial disease or model'), Patch(fc=ORANGE, label='non-primary disease or model')]
    ax.legend(handles=hs, loc='lower left', fontsize=5.4, handlelength=1); panel(ax, 'a', 'The two coefficients mirror each other', 'exploratory')
    ax = fig.add_subplot(gs[0, 1]); ax.plot([-2, 2.3], [-2, 2.3], color=INK2, lw=0.7, ls='--', zorder=0)
    for r in E.itertuples():
        c, m = sty(r.dataset); ax.plot([r.one_lo, r.one_hi], [r.pi_c] * 2, color=c, lw=0.5, alpha=0.6); ax.scatter([r.one_component], [r.pi_c], s=22, marker=m, color=c, edgecolor='white', linewidth=0.6, zorder=3)
        if r.dataset in lab and not r.dataset.startswith(('Exercise', 'Myotubes')): ax.annotate(lab[r.dataset][0], (r.one_component, r.pi_c), xytext=(5, -2), textcoords='offset points', fontsize=5.4)
    zero(ax); zero(ax, vertical=False); ax.set_xlim(-0.6, 2.4); ax.set_ylim(-3.9, 2.3); ax.set_xlabel('One-component coefficient (regression on ĉ only)'); ax.set_ylabel('Two-component coefficient, π$_c$'); ax.text(1.75, 1.45, 'equal', fontsize=5.6, color=INK2, rotation=27); panel(ax, 'b', 'Two-component against one-component coefficient', 'exploratory')
    # c: OXPHOS and mitochondrial translation
    E6 = tsv(f'{EX}/E6_oxphos_direction.tsv'); E1 = tsv(f'{EX}/E1_gene_set_fits.tsv'); order = [d for c, _ in CLASSES for d in dict.fromkeys(E1[E1.cls == c].dataset)]; order = [d for d in order if not d.startswith(('Myotubes: p', 'Myotubes: a'))]; cls = E1.drop_duplicates('dataset').set_index('dataset').cls
    ax = fig.add_subplot(gs[1, :]); x = np.arange(len(order))
    for off, name, mk, fill in ((-0.17, 'OXPHOS (MitoCarta3.0)', 'o', True), (0.17, 'Mitochondrial translation (MitoCarta3.0)', 'D', False)):
        d = E6[E6.gene_set == name].set_index('dataset').reindex(order)
        for xi, (ds, r) in zip(x, d.iterrows()):
            c, _ = sty(ds); ax.plot([xi + off] * 2, [r.lo, r.hi], color=c, lw=1.1); ax.scatter([xi + off], [r.median_log2FC], s=20 if fill else 16, marker=mk, facecolor=c if fill else 'white', edgecolor='white' if fill else c, linewidth=0.6 if fill else 1.0, zorder=3)
    for i in range(1, len(order)):
        if cls[order[i]] != cls[order[i - 1]]: ax.axvline(i - 0.5, color=GRID, lw=0.7)
    zero(ax, vertical=False); ax.set_xticks(x); ax.set_xticklabels([short(d) for d in order], rotation=45, ha='right', fontsize=5.6); ax.set_ylabel('Median log2 difference of the gene set'); ax.set_xlim(-0.6, len(order) - 0.4)
    ax.legend(handles=[Line2D([], [], marker='o', color=INK2, ms=4, lw=1.1, label='OXPHOS'), Line2D([], [], marker='D', color=INK2, mfc='white', ms=3.6, lw=1.1, label='Mitochondrial translation')] + hs[3:] + [Patch(fc=AQUA, label='myotubes / exercise')], loc='lower left', fontsize=5.6, ncol=5, bbox_to_anchor=(0.0, 0.985), columnspacing=1.2); ax.set_title('c  Direction of OXPHOS and mitochondrial-translation genes', loc='left', pad=32); ax.annotate('EXPLORATORY', xy=(0, 1), xycoords='axes fraction', xytext=(1, 21), textcoords='offset points', fontsize=5.2, color='white', bbox=dict(boxstyle='round,pad=0.25', fc=GREY, ec='none'))
    save(fig, 'Figure6_two_coefficients_oxphos')

def figS():
    start('Supplementary Figure 1'); E4 = tsv(f'{EX}/E4_per_patient.tsv'); fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.7), sharey=True); fig.subplots_adjust(wspace=0.08, bottom=0.2, top=0.82)
    def gcol(g): return ORANGE if 'non_primary' in g else BLUE
    for ax, (ds, lab) in zip(axs, ((['GSE43698 mito', 'GSE43698 dystrophy'], 'GSE43698'), (['GSE129811'], 'GSE129811'), (['GSE18715'], 'GSE18715'))):
        d = E4[E4.dataset.isin(ds)]
        for r in d.itertuples():
            mk = 'o' if 'TK2' in r.group else 's' if 'deletion' in r.group else 'D' if 'non_primary' in r.group else 'o'; ax.plot([r.log2diff_GDF15] * 2, [r.pi_c_lo, r.pi_c_hi], color=gcol(r.group), lw=0.6); ax.scatter([r.log2diff_GDF15], [r.pi_c], s=20, marker=mk, color=gcol(r.group), edgecolor='white', linewidth=0.5, zorder=3)
        zero(ax, vertical=False); zero(ax); ax.set_xlabel('GDF15, log2 difference from the control mean' if lab == 'GSE129811' else ''); ax.text(0.03, 0.97, f'{lab}\n{d.n_controls.iloc[0]} controls', transform=ax.transAxes, va='top', fontsize=6)
    axs[0].set_ylabel('Patient-level coefficient π$_c$'); axs[0].legend(handles=[Line2D([], [], marker='o', ls='', color=BLUE, ms=4, label='TK2 deficiency'), Line2D([], [], marker='s', ls='', color=BLUE, ms=4, label='mtDNA deletion'), Line2D([], [], marker='D', ls='', color=ORANGE, ms=4, label='dystrophy')], loc='lower right', fontsize=5.4); panel(axs[0], '', 'Patient-level coefficient against GDF15 induction', 'exploratory'); save(fig, 'FigureS1_patient_level')
    start('Supplementary Figure 2'); g = tsv('analysis/v2/mdx_genotype.tsv'); fig, ax = plt.subplots(figsize=(4.6, 3.0)); regs = ['Control', 'miR-133b-/-', 'mdx', 'mdx/miR-133b-/-']; g['x'] = g.registered.map({r: i for i, r in enumerate(regs)}); g = g.sort_values(['x', 'run']); g['pos'] = g.x + (g.groupby('x').cumcount() - 1.5) * 0.2
    ax.bar(g.pos, g['C'], width=0.17, color=BLUE, label='C (wild type)'); ax.bar(g.pos, -g['T'], width=0.17, color=ORANGE, label='T (mdx, nonsense)'); zero(ax, vertical=False, color=INK2)
    for r in g.itertuples():
        if r.C + r.T == 0: ax.text(r.pos, 0.6, 'no\nreads', fontsize=4.8, ha='center', va='bottom', color=INK2)
    ax.set_xticks(range(4)); ax.set_xticklabels(regs); ax.set_xlabel('Genotype registered in GEO (GSE156267)'); ax.set_ylabel('Reads at the mdx site (Dmd exon 23)'); ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f'{abs(int(v))}')); ax.legend(loc='upper right', fontsize=5.8); panel(ax, '', 'Reads at the mdx mutation site by registered genotype', 'post hoc'); save(fig, 'FigureS2_mdx_reads')
    start('Supplementary Figure 3'); s = tsv('analysis/p4/real/qc/GSE43698_sex_call.tsv'); sg = tsv('analysis/p4/real/qc/sex_genes.tsv'); sg = sg[sg.dataset == 'GSE43698'].pivot_table(index='sample', columns='gene', values='value'); s['XIST'] = s.gsm.map(sg.XIST); s['Y'] = s.gsm.map(sg[['RPS4Y1', 'DDX3Y', 'KDM5D', 'UTY', 'EIF1AY']].mean(1)); fig, ax = plt.subplots(figsize=(3.6, 3.3))
    for reg, col in (('male', BLUE), ('female', ORANGE)):
        d = s[s.sex_registered == reg]; dis = d.sex_registered != d.sex_expr; ax.scatter(d.Y[~dis], d.XIST[~dis], s=22, color=col, edgecolor='white', linewidth=0.5, label=f'registered {reg}'); ax.scatter(d.Y[dis], d.XIST[dis], s=30, facecolor='white', edgecolor=col, linewidth=1.2, marker='D')
    for r in s[s.sex_registered != s.sex_expr].itertuples(): ax.annotate(f'{r.gsm}\n{r.group.split(" (")[0].replace("Muscular Dystrophy", "MD").replace(" deficiency", "")}', (r.Y, r.XIST), xytext=(5, -3 if r.XIST > 9 else 3), textcoords='offset points', fontsize=4.6)
    xx = np.array([5.5, 10.5]); ax.plot(xx, xx + 0.94, color=INK2, lw=0.6, ls='--'); ax.set_xlabel('Mean of five Y-linked genes (log2 intensity)'); ax.set_ylabel('XIST (log2 intensity)'); ax.legend(handles=ax.get_legend_handles_labels()[0] + [Line2D([], [], marker='D', ls='', mfc='white', mec=INK2, ms=4.5, label='registered sex disagrees')], loc='lower left', fontsize=5.4); panel(ax, '', 'GSE43698: sex genes and registered sex', 'quality control'); save(fig, 'FigureS3_GSE43698_sex')
FIGS.update({'4': fig4, '5': fig5, '6': fig6, 'S': figS})
