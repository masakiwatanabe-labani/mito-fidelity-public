#!/usr/bin/env python3
"""Main figures 1-6 and Figure M1 of Supplementary Methods S1 (revision 3, instruction v15).
Numbering: Figure 2 mouse component, 3 predictions and sensitivity, 4 direct similarity (post hoc), 5 indicators and gene sets,
6 two coefficients and OXPHOS; the simulation figure (Figure 2 until revision 2) is Figure M1.
Usage (from the repository root): env/venv/bin/python figures/make_figures.py [figure numbers...]
All numbers come from result files (recorded in figures/SOURCES_figures.md). The status of each panel (pre-specified,
secondary, post hoc, exploratory or simulation) is recorded in the code (tag=..., status_tag(...)) and given in the figure
legends; since instruction v24 it is not drawn in the image (figures/common.py, SHOW_STATUS_TAG = False). The words in Figure 1
(registered / exploratory / post hoc analyses) are content of that figure, not tags. Text sizes are those written in the code
times FONT_SCALE (figures/common.py), not below MIN_FONT. Width 17 cm; height at most 23 cm."""
import sys, subprocess
sys.path.insert(0, 'figures')
from common import *
from matplotlib.patches import FancyBboxPatch, Patch
from matplotlib.lines import Line2D
import matplotlib.dates as mdates


def ncase(xfile):
    """n (case, control) from a design file written by the effect scripts: controls are the rows with 0 in every
    contrast column."""
    con = np.array([float(x) for x in open(src(xfile)).readline().split(':')[1].split(',')])
    X = pd.read_csv(xfile, sep='\t', comment='#').drop(columns=['sample', 'strata']).values.astype(float)
    case = (X[:, con != 0] != 0).any(1)
    return int(case.sum()), int((~case).sum())


def box(ax, x, y, w, h, text, fc='white', ec=INK2, fs=6.0, bold=False, lw=0.7):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.004,rounding_size=0.012', fc=fc, ec=ec, lw=lw, clip_on=False))   # not cut at the axes limits
    ax.text(x + w / 2, y + h / 2, text, ha='center', va='center', fontsize=FS(fs), fontweight='bold' if bold else 'normal',
            linespacing=1.25)


def arrow(ax, x0, y0, x1, y1):
    ax.annotate('', xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle='-|>', color=INK2, lw=0.7, shrinkA=0, shrinkB=0, mutation_scale=7))


# ====================================================================================================== Figure 1
def timeline_data():
    """Tags (commit times from git), pushes (local reflog of origin/main; kept in figures/data when available) and the
    commits of results that carry no tag."""
    fmt = '%(refname:short)\t%(*objectname:short)%(objectname:short)\t%(*committerdate:iso-strict)%(committerdate:iso-strict)'
    out = subprocess.run(['git', 'for-each-ref', 'refs/tags', '--format=' + fmt], capture_output=True, text=True).stdout
    rows = []
    for l in out.strip().split('\n'):
        t, h, d = l.split('\t')
        rows.append(dict(tag=t, commit=h[:7], commit_time=d[:25]))
    tl = pd.DataFrame(rows)
    tl['time'] = pd.to_datetime(tl.commit_time.str[:19])
    tl = tl.sort_values('time')
    os.makedirs('figures/data', exist_ok=True)
    tl.to_csv('figures/data/timeline_tags.tsv', sep='\t', index=False)
    ref = subprocess.run(['git', 'reflog', 'show', 'origin/main', '--date=iso-strict', '--format=%h\t%gd\t%gs'],
                         capture_output=True, text=True).stdout.strip()
    # The stored record is kept as it is unless UPDATE_PUSHES=1 (last rewritten on 18 December 2026, instruction v21, section 7:
    # all pushes of the local record up to the results of post hoc item 9; only pushes inside the four time axes are drawn).
    # It is rewritten from the local reflog only when UPDATE_PUSHES=1 is set.
    if ref and os.environ.get('UPDATE_PUSHES') == '1':
        pr = []
        for l in ref.split('\n'):
            h, gd, gs = l.split('\t')
            if 'push' in gs:
                pr.append(dict(commit=h, push_time=gd.split('{')[1].rstrip('}')))
        pd.DataFrame(pr).iloc[::-1].to_csv('figures/data/timeline_pushes.tsv', sep='\t', index=False)
    # The record of pushes is kept in figures/data/timeline_pushes.tsv; it is no longer drawn in Figure 1b (instruction v22)
    # and is read by figures/make_tables.py for Supplementary Table S1 (column first_push_time).
    src('figures/data/timeline_tags.tsv')
    # commits without a tag that are shown: exploratory analyses and the results of the post hoc analyses
    rows = []
    for h in RESULT_COMMITS:
        d, subj = subprocess.run(['git', 'log', '-1', '--format=%cI\t%s', h], capture_output=True, text=True).stdout.strip().split('\t')
        rows.append(dict(commit=h, commit_time=d, subject=subj))
    cm = pd.DataFrame(rows)
    cm.to_csv('figures/data/timeline_commits.tsv', sep='\t', index=False)
    src('figures/data/timeline_commits.tsv')
    cm['time'] = pd.to_datetime(cm.commit_time.str[:19])
    return tl, cm


RESULT_COMMITS = ['11fb8c0', 'a839eff', '1e8b7ab', '124e002', 'c500b24', 'b48505d', 'e3695d3']


def fig1():
    start('Figure 1')
    fig = plt.figure(figsize=(W, 8.5))
    ax = fig.add_axes([0.0150, 1 - (1 - 0.405) * 8.2 / 8.5, 0.976, 0.588 * 8.2 / 8.5])     # panel a keeps its size and its distance from the top (figure 8.2 in high before plan version 1.4)       # whole panel 6 px to the right: equal margins left and right of the boxes
    ax.set_xlim(0, 1)
    ax.set_ylim(0.36, 1)
    ax.axis('off')
    ax.text(-0.0031, 0.99, 'a  Study design and data', fontsize=FS(8), fontweight='bold', va='top')
    ME, TE = 'analysis/effects', 'analysis/p4/real/effects'
    nn = lambda d, t: '%d vs %d' % ncase(f'{d}/{t}/X.tsv')
    groups = [('Chchd10', [('GSE273310', 'G58R knock-in')]), ('Cox10', [('GSE224780', 'muscle knockout')]),
              ('Twinkle', [('GSE199201', 'K320E, muscle'), ('GSE18119', 'Deletor, array')]),
              ('Polg', [('CRA022003', 'exonuclease del., muscle'), ('GSE21189', 'D257A mutator, array')])]
    ax.text(0.0, 0.925, 'Estimation: mouse skeletal muscle (model vs control)', fontsize=FS(6.6), fontweight='bold')
    y = 0.86
    for g, ds in groups:
        box(ax, 0.0, y - 0.04 * len(ds) + 0.005, 0.07, 0.04 * len(ds) - 0.01, g, fc=PALE_BLUE, ec=BLUE, bold=True, fs=5.8)
        for i, (t, lab) in enumerate(ds):
            box(ax, 0.078, y - 0.04 * (i + 1) + 0.005, 0.30, 0.03, f'{t}  {lab}  ({nn(ME, t)})', fs=5.3)
        y -= 0.04 * len(ds) + 0.012
    ytop_c, ybot_c = 0.895, y + 0.012
    yc = (ytop_c + ybot_c) / 2
    box(ax, 0.40, yc - 0.045, 0.108, 0.09, 'Common\ncomponent ĉ\n(mean of\n4 groups)', fc=PALE_BLUE, ec=BLUE, bold=True, fs=5.8)
    arrow(ax, 0.380, yc, 0.398, yc)
    y -= 0.02
    y0n = y
    for t, lab in (('GSE156267_regrouped', 'mdx, genotype from reads'), ('GSE217928', 'denervation'), ('GSE330085', 'C26 cachexia')):
        box(ax, 0.078, y - 0.035, 0.30, 0.03, f'{t.split("_")[0]}  {lab}  ({nn(ME, t)})', fs=5.3)
        y -= 0.04
    yn = (y0n + y) / 2
    box(ax, 0.0, y + 0.01, 0.07, y0n - y - 0.015, 'Injury\nmodels', fc=PALE_ORANGE, ec=ORANGE, bold=True, fs=5.6)
    box(ax, 0.40, yn - 0.04, 0.108, 0.08, 'Non-specific\ninjury\ncomponent n̂', fc=PALE_ORANGE, ec=ORANGE, bold=True, fs=5.8)
    arrow(ax, 0.380, yn, 0.398, yn)
    ymid = (yc + yn) / 2
    box(ax, 0.526, ymid - 0.085, 0.142, 0.17, 'Target effect\nregressed on (ĉ, n̂)\nwith errors-in-\nvariables correction\n\n'
        'coefficient π$_c$:\nmouse mito mean = 1', fc=LIGHT, fs=5.6)
    arrow(ax, 0.510, yc, 0.524, ymid + 0.03)
    arrow(ax, 0.510, yn, 0.524, ymid - 0.03)
    # held-out block: predictions by name; the registered number is given in small type
    x0 = 0.688
    ax.text(x0, 0.925, 'Held-out data: opened once', fontsize=FS(6.6), fontweight='bold')
    rows = [('2', [('GSE43698_mito', 'human mito'), ('GSE129811_0m', 'human mito'), ('GSE18715', 'human mito')], '> 0'),
            ('3', [('GSE43698_internal', 'mito vs dystrophy')], '> 0'),
            ('5', [('GSE6011_DMD', 'human DMD'), ('GSE38417_DMD', 'human DMD'), ('GSE109178_DMD', 'human DMD')], '> 0'),
            ('6', [('GSE132234_3inhibitors', 'myotubes + inhibitors')], '> 0'),
            ('7', [('GSE221210_steady', 'exercise training')], '< 0.3')]
    yy = 0.895
    for p, ds, rule in rows:
        h = 0.027 * len(ds) + 0.05
        box(ax, x0, yy - h, 0.992 - x0, h, '')
        ax.text(x0 + 0.007, yy - 0.014, PRED[p], fontsize=FS(5.8), fontweight='bold', va='center')
        which = 'coefficient of n̂' if p == '5' else 'coefficient of ĉ'
        ax.text(x0 + 0.007, yy - 0.034, f'(prediction {p})   rule: interval of the {which} {rule}', fontsize=FS(4.9),
                va='center', color=INK2)
        for i, (t, lab) in enumerate(ds):
            ax.text(x0 + 0.013, yy - 0.058 - 0.027 * i, f'{t.split("_")[0]}  {lab}  ({nn(TE, t)})', fontsize=FS(5.2),
                    va='center', color=INK2)
        arrow(ax, 0.670, ymid, x0 - 0.003, yy - h / 2)
        yy -= h + 0.009
    ax.text(x0, yy - 0.006, 'Human cohorts were never used to estimate\nthe components. '
            'Mouse leave-one-group-out\n(prediction 1) is post hoc since v1.2.', fontsize=FS(5.1), color=INK2, va='top')
    ax.text(0.0, y - 0.02, 'n: model/patient vs control samples, read from the design files of the fitted contrasts.',
            fontsize=FS(5.1), color=INK2, va='top')

    # ---- b: order of the plans, the results and the retrieval of the held-out data (instruction v22). Order only:
    #      the items are placed at equal intervals in the order of their commit times; dates, times, hashes and pushes
    #      are in Supplementary Table S1. Colour = kind of analysis; shape = plan or results.
    tl, cm = timeline_data()
    # tag or commit: (kind, plan or results, description)
    ITEM = {'prereg-v1.0': ('registered', 'plan', 'Preregistration v1.0'),
            'prereg-v1.1': ('registered', 'plan', 'v1.1: corrections\nbefore estimation'),
            'phase3-prereg-v1.1': ('registered', 'results', 'Mouse results frozen:\nleave-one-group-out\nundecidable'),
            'prereg-v1.2': ('registered', 'plan', 'v1.2: mdx genotype\nassigned from reads;\nleave-one-group-out\nbecomes post hoc'),
            'prereg-v1.2-clarified': ('registered', 'plan', 'Clarification 1:\n8 points,\nbefore opening'),
            'prereg-v1.2-clarified-2': ('registered', 'plan', 'Clarification 2:\nsex in GSE43698,\nafter QC, before\ndecisions'),
            'phase4-results-v1.2': ('registered', 'results', 'Results of the registered\nanalyses frozen'),
            '11fb8c0': ('exploratory', 'results', 'Exploratory analyses\n(after the decisions)'),
            'posthoc-plan-v1': ('post hoc', 'plan', 'Plan of the post hoc\nanalyses'),
            'a839eff': ('post hoc', 'results', 'Results'),
            '1e8b7ab': ('post hoc', 'results', 'Results'),
            'posthoc-plan-v1.1': ('post hoc', 'plan', 'Plan v1.1:\none analysis added'),
            '124e002': ('post hoc', 'results', 'Results'),
            'posthoc-plan-v1.2': ('post hoc', 'plan', 'Plan v1.2:\none analysis added'),
            'c500b24': ('post hoc', 'results', 'Results'),
            'posthoc-plan-v1.3': ('post hoc', 'plan', 'Plan v1.3:\ntwo analyses added'),
            'b48505d': ('post hoc', 'results', 'Results'),
            'posthoc-plan-v1.4': ('post hoc', 'plan', 'Plan v1.4:\none analysis added'),
            'e3695d3': ('post hoc', 'results', 'Results')}
    KCOL = {'registered': BLUE, 'exploratory': AQUA, 'post hoc': PURPLE}
    ev = pd.concat([tl.assign(name=tl.tag, is_tag=True), cm.assign(name=cm.commit, is_tag=False)], ignore_index=True)
    assert set(ev.name) == set(ITEM) and len(ev) == 19, set(ev.name) ^ set(ITEM)
    ev = ev.sort_values('time', kind='stable').reset_index(drop=True)
    assert ev.time.is_monotonic_increasing and ev.time.is_unique          # the order drawn is the order of the commit times
    names = list(ev.name)
    i_open = names.index('prereg-v1.2-clarified-2')                      # first item after the held-out data were retrieved
    i_post = names.index('posthoc-plan-v1')                              # the second row starts with the post hoc analyses
    assert names[i_open - 1] == 'prereg-v1.2-clarified' and all(ITEM[n][0] == 'post hoc' for n in names[i_post:]) and \
        all(ITEM[n][0] != 'post hoc' for n in names[:i_post])
    fig.text(0.012, 0.394, 'b  Order of the analysis plans and the results (git tags and commits)', fontsize=FS(8), fontweight='bold')
    ab = fig.add_axes([0.03, 0.054, 0.955, 0.327])
    ab.set_xlim(0, 1)
    ab.set_ylim(0, 1)
    ab.axis('off')
    N = len(ev)
    X0, DX = 0.057, 0.0895                                                # equal intervals, the same in both rows
    xs = [X0 + DX * (k if k < i_post else k - i_post) for k in range(N)]
    xb = (xs[i_open - 1] + xs[i_open]) / 2                               # boundary between closed and open
    rows = [dict(y=0.73, lo=0.465, hi=0.96, idx=range(0, i_post)), dict(y=0.125, lo=0.02, hi=0.395, idx=range(i_post, N))]
    x_end = [1.0, min(xs[N - 1] + DX / 2, 1.0)]
    # background: blue while the held-out data were closed, orange from the retrieval to the last item
    ab.add_patch(plt.Rectangle((0, rows[0]['lo']), xb, rows[0]['hi'] - rows[0]['lo'], fc=PALE_BLUE, alpha=0.45, lw=0, zorder=0))
    ab.add_patch(plt.Rectangle((xb, rows[0]['lo']), x_end[0] - xb, rows[0]['hi'] - rows[0]['lo'], fc=PALE_ORANGE, alpha=0.6, lw=0, zorder=0))
    ab.add_patch(plt.Rectangle((0, rows[1]['lo']), x_end[1], rows[1]['hi'] - rows[1]['lo'], fc=PALE_ORANGE, alpha=0.6, lw=0, zorder=0))
    ab.plot([xb, xb], [rows[0]['lo'], rows[0]['hi'] + 0.012], color=INK2, lw=0.6, zorder=1)
    ab.text(0.004, rows[0]['hi'] + 0.018, 'held-out data closed', fontsize=FS(5.3), color=INK2, va='bottom')
    ab.text(xb, rows[0]['hi'] + 0.018, 'held-out data retrieved', fontsize=FS(5.3), color=INK2, va='bottom', ha='center')
    ab.text(x_end[0] - 0.004, rows[0]['hi'] + 0.018, 'held-out data open', fontsize=FS(5.3), color=INK2, va='bottom', ha='right')
    ab.text(x_end[1] - 0.004, rows[1]['hi'] + 0.018, 'held-out data open', fontsize=FS(5.3), color=INK2, va='bottom', ha='right')

    def bracket(k0, k1, y, label):                                       # section heading with a thin bracket over items k0..k1
        xa, xz = xs[k0] - DX * 0.42, xs[k1] + DX * 0.42
        ab.plot([xa, xa, xz, xz], [y - 0.016, y, y, y - 0.016], color=INK2, lw=0.5, zorder=1)
        ab.text((xa + xz) / 2, y + 0.008, label, fontsize=FS(5.3), color=INK2, ha='center', va='bottom')

    i_expl = names.index('11fb8c0')
    bracket(i_open, i_expl - 1, 0.915, 'registered analyses')
    bracket(i_expl, i_expl, 0.915, 'exploratory analyses')
    bracket(i_post, N - 1, 0.35, 'post hoc analyses (plan recorded before each run)')
    for r, xe in zip(rows, x_end):
        ks = list(r['idx'])
        ab.annotate('', xy=(xe - 0.004, r['y']), xytext=(max(xs[ks[0]] - DX * 0.5, 0.0), r['y']),
                    arrowprops=dict(arrowstyle='-|>', color=INK2, lw=0.8, shrinkA=0, shrinkB=0, mutation_scale=6), zorder=1)
        for k in ks:
            n = names[k]
            kind, what, desc = ITEM[n]
            # first row: labels alternate above and below; second row: plans above, results below
            up = (k % 2 == 0) if r is rows[0] else (what == 'plan')
            ab.plot([xs[k], xs[k]], [r['y'], r['y'] + (0.045 if up else -0.045)], color=GREY, lw=0.6, zorder=1)
            ab.scatter([xs[k]], [r['y']], s=26, color=KCOL[kind], zorder=3, edgecolor='white', linewidth=0.8, marker='o' if what == 'plan' else 's')
            # the two labels next to the boundary line are set against it (right- and left-aligned); the one after it has its tag name on two lines
            xt, ha = (xb + 0.006, 'left') if k == i_open else (xb - 0.006, 'right') if k == i_open - 1 else (xs[k], 'center')
            nl = n.replace('-clarified-2', '-\nclarified-2')
            ab.text(xt, r['y'] + (0.055 if up else -0.055), f'{nl}\n{desc}' if ev.is_tag[k] else desc, fontsize=FS(5.0), ha=ha,
                    va='bottom' if up else 'top', linespacing=1.15)
    mk = lambda m, c, lab: Line2D([], [], marker=m, ls='', color=c, ms=4.5, label=lab)
    fig.legend(handles=[mk('o', BLUE, 'registered analyses: plan (tag)'), mk('s', BLUE, 'registered analyses: frozen results (tag)'),
                        mk('s', AQUA, 'exploratory analyses (commit)'), mk('o', PURPLE, 'post hoc analyses: plan (tag)'),
                        mk('s', PURPLE, 'post hoc analyses: results (commit)')],
               loc='lower left', bbox_to_anchor=(0.03, 0.0), fontsize=FS(5.4), handletextpad=0.2, ncol=3, columnspacing=1.5)
    save(fig, 'Figure1_design_timeline')


# ====================================================================================================== Figure M1 (Supplementary Methods S1)
def figM1():
    start('Figure M1')
    fig, axs = plt.subplots(2, 2, figsize=(W, 6.6))
    fig.subplots_adjust(hspace=0.48, wspace=0.3, left=0.078, right=0.985, top=0.955, bottom=0.085)
    M = {'single': ('Naive projection (one component)', GREY, 'o'), 'joint': ('Joint regression, no correction', ORANGE, 's'),
         'eiv': ('Errors-in-variables correction', BLUE, 'D')}
    # a: attenuation; three methods side by side for each condition, no connecting lines
    d = tsv('sim/results_v1/main_summary_bias_coverage_by_design.tsv')
    d = d.groupby(['twobytwo', 'effect'], sort=False)[[f'{m}_h_rnaseq_ratio' for m in M]].mean().reset_index()
    ax = axs[0, 0]
    x = np.arange(len(d))
    for i, (m, (lab, c, mk)) in enumerate(M.items()):
        xx = x + (i - 1) * 0.2
        ax.vlines(xx, 0, d[f'{m}_h_rnaseq_ratio'], color=c, lw=0.8, alpha=0.5)
        ax.scatter(xx, d[f'{m}_h_rnaseq_ratio'], marker=mk, color=c, s=24, label=lab, edgecolor='white', linewidth=0.6, zorder=3)
    for xi in x[:-1]:
        ax.axvline(xi + 0.5, color=GRID, lw=0.6)
    ax.axhline(1, color=INK2, lw=0.6, ls='--')
    ax.set_xticks(x)
    ax.set_xticklabels([f'n = {t.split("-")[0]}/group\neffect SD {e:g}' for t, e in zip(d.twobytwo, d.effect)])
    ax.set_ylabel('Estimated coefficient ÷ true coefficient')
    ax.set_ylim(0, 1.72)
    ax.set_yticks(np.arange(0, 1.21, 0.2))
    ax.set_xlim(-0.5, len(d) - 0.5)
    ax.legend(loc='upper left', bbox_to_anchor=(0.0, 1.0), title='first design (2 × 2 mouse data projected onto human RNA-seq)', title_fontsize=FS(5.6),
              alignment='left', handletextpad=0.2)
    panel(ax, 'a', 'Attenuation of a projected coefficient', 'simulation')
    # b: false positives against the correlation between components; first design (3 methods) and the adopted method
    d = tsv('sim/results_v1/main_summary_predictions_by_rho.tsv')
    d = d.groupby('rho')[[f'{m}_P1_fe_null_sig' for m in M]].mean().reset_index()
    ax = axs[0, 1]
    for m, (lab, c, mk) in M.items():
        ax.plot(d.rho, d[f'{m}_P1_fe_null_sig'], marker=mk, color=c, lw=1.1, ms=4.5, label='first design: ' + lab.split(' (')[0].lower(), mec='white', mew=0.6)
    v7 = tsv('sim/results/loo_final_v7.tsv')
    edges = [0, 0.15, 0.4, 0.6, 0.8, 0.9001]
    v7['bin'] = pd.cut(v7.rho, edges, right=False)
    b = v7.groupby('bin', observed=True).agg(rho=('rho', 'mean'), fp=('hm_A0_comb_pos', 'mean'), fpmax=('hm_A0_comb_pos', 'max'), n=('rho', 'size'))
    ax.plot(b.rho, b.fp, marker='^', color=AQUA, lw=1.4, ms=5.5, mec='white', mew=0.6, zorder=4,
            label=f'adopted method: model-specific variation in the error\n({len(v7)} conditions × {int(v7.reps_ok.median())} replicates;\nmean and maximum per ρ bin)')
    ax.vlines(b.rho, b.fp, b.fpmax, color=AQUA, lw=0.8, zorder=3)
    ax.axhline(0.025, color=INK2, lw=0.6, ls='--')
    ax.text(0.9, 0.04, 'nominal 0.025', fontsize=FS(5.4), ha='right', color=INK2)
    ax.set_xlabel('True correlation between the two components (ρ)')
    ax.set_ylabel('False-positive rate (lower limit > 0;\ntarget has no first component)')
    ax.set_ylim(-0.03, 1.62)
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.set_xticks(d.rho)
    ax.legend(loc='upper left', bbox_to_anchor=(0.0, 1.0), fontsize=FS(5.6), handlelength=2.2)
    panel(ax, 'b', 'Correlated components and false positives', 'simulation')
    # c: similarity of leave-one-out components with and without a common component
    ax = axs[1, 0]
    bins = np.linspace(0.5, 1, 26)
    nlow = int((v7.corr_loo_pairs_B < 0.5).sum() + (v7.corr_loo_pairs < 0.5).sum())
    ax.hist(v7.corr_loo_pairs_B, bins=bins, color=ORANGE, alpha=0.85, edgecolor='white', linewidth=0.4,
            label='No common component\n(median ' + num(f'{v7.corr_loo_pairs_B.median():.2f}') + ')')
    ax.hist(v7.corr_loo_pairs, bins=bins, color=BLUE, alpha=0.75, edgecolor='white', linewidth=0.4,
            label='Common component present\n(median ' + num(f'{v7.corr_loo_pairs.median():.2f}') + ')')
    ax.set_xlim(0.5, 1.0)
    ax.set_xlabel('Correlation between leave-one-group-out components')
    ax.set_ylabel(f'Simulation conditions (of {len(v7)})')
    ax.legend(loc='upper right', bbox_to_anchor=(1.09, 1.02), handlelength=1.0, title=None if nlow == 0 else f'{nlow} values below 0.5 not shown')   # upper right: clear of the bars
    panel(ax, 'c', 'Leave-one-group-out components agree\n    even under the null', 'simulation')
    # d: coverage of the adopted interval
    ax = axs[1, 1]
    v10 = tsv('sim/results/loo_v10.tsv')
    cols = [('2', 'hm_A_comb_cover'), ('3', 'ic_A_comb_cover'), ('5', 'hdn_A_an_cover'), ('6', 'myo_A_comb_cover'), ('7', 'ex_A_comb_cover')]
    rng = np.random.default_rng(1)
    for i, (p, c) in enumerate(cols):
        for j, (dd, col, off) in enumerate(((v7, GREY, -0.19), (v10, BLUE, 0.19))):
            v = dd[c].dropna().values
            ax.scatter(i + off + rng.uniform(-0.13, 0.13, len(v)), v, s=3 if j == 0 else 7, color=col, alpha=0.45 if j == 0 else 0.85, linewidth=0, zorder=2)
            ax.plot([i + off - 0.15, i + off + 0.15], [np.median(v)] * 2, color=INK, lw=1.1, zorder=3)
    ax.axhline(0.95, color=INK2, lw=0.6, ls='--')
    ax.axhline(0.90, color=INK2, lw=0.6, ls=':')
    ax.text(4.48, 0.951, 'nominal', fontsize=FS(5.4), ha='right', va='bottom', color=INK2)
    ax.text(4.48, 0.889, 'criterion 0.90', fontsize=FS(5.4), ha='right', va='top', color=INK2)
    ax.set_xticks(range(5))
    ax.set_xticklabels([])
    ax.tick_params(axis='x', length=0)
    ax.set_ylim(0.66, 1.005)
    ax.set_xlim(-0.5, 4.5)
    for i, (p, _) in enumerate(cols):
        pred_head(ax, i, -0.025, p, fs=5.4, below=True, transform=ax.get_xaxis_transform())
    ax.set_ylabel('Coverage of the 95% interval')
    ax.legend(handles=[Line2D([], [], marker='o', ls='', color=GREY, ms=3, label=f'{len(v7)} conditions (wide range)'),
                       Line2D([], [], marker='o', ls='', color=BLUE, ms=4, label=f'{len(v10)} conditions near the\nmeasured mouse values'),
                       Line2D([], [], color=INK, lw=1.1, label='median')], loc='lower left')
    panel(ax, 'd', 'Coverage of the adopted interval', 'simulation')
    save(fig, 'FigureM1_simulations')


# ====================================================================================================== Figure 2
def fig2():
    start('Figure 2')
    fig = plt.figure(figsize=(W, 7.8))
    # a: leave-one-group-out, groups as registered vs genotype assigned from reads
    ax = fig.add_axes([0.10, 0.555, 0.36, 0.41])
    reg = tsv('analysis/results/prediction1.tsv').set_index('group')
    cor = tsv(f'{R4}/prediction1_posthoc.tsv').set_index('group')
    G = list(cor.index)
    for i, g in enumerate(G):
        y = len(G) - 1 - i
        r = cor.loc[g]
        ax.plot([r.lower, r['upper']], [y + 0.17] * 2, color=BLUE, lw=1.4)
        ax.scatter([r.pi_c], [y + 0.17], s=22, color=BLUE, zorder=3, edgecolor='white', linewidth=0.6)
        r0 = reg.loc[g]
        ax.scatter([r0.pi_c], [y - 0.17], s=22, facecolor='white', edgecolor=GREY, linewidth=1.0, zorder=3)
        ax.text(2.55, y - 0.17, 'no interval\n(' + num(f'{r0.boot_fail:.0%}') + ' of resamples failed)', fontsize=FS(5.0), color=INK2, va='center', ha='right', linespacing=1.1)
    zero(ax)
    ax.set_yticks(range(len(G)))
    ax.set_yticklabels(G[::-1])
    ax.set_ylim(-0.6, len(G) - 0.4)
    ax.set_xlim(-0.35, 2.6)
    ax.set_xlabel('Coefficient of the component built without the group')
    ax.legend(handles=[Line2D([], [], marker='o', color=BLUE, ms=4.5, lw=1.4, label='mdx genotype assigned from reads (v1.2)'),
                       Line2D([], [], marker='o', ls='', mfc='white', mec=GREY, ms=4.5, label='groups as registered in GEO (v1.1)')],
              loc='upper left', bbox_to_anchor=(-0.02, -0.125), fontsize=FS(5.8))
    panel(ax, 'a', 'Mouse leave-one-group-out', 'post hoc')
    # b: largest and smallest loadings (mouse gene symbols, italic)
    ax = fig.add_axes([0.655, 0.555, 0.325, 0.41])
    c = tsv(f'{R4}/components.tsv').sort_values('c_tilde')
    k = 15
    d = pd.concat([c.head(k), c.tail(k)])
    y = np.arange(len(d))
    ax.barh(y, d.c_tilde, color=[ORANGE] * k + [BLUE] * k, height=0.72)
    ax.set_yticks(y)
    ax.set_yticklabels(d.symbol, fontsize=FS(5.6), fontstyle='italic')
    zero(ax)
    ax.set_xlabel(f'Loading c̃ (log2 difference);\n{k} + {k} of {count(len(c))} genes')
    ax.set_ylim(-0.7, len(d) - 0.3)
    ax.set_xticks([-2, -1, 0, 1, 2, 3])                                       # the ticks of the figure before instruction v24
    panel(ax, 'b', 'Largest and smallest loadings', 'post hoc')
    # c: concentration of gene sets in the loading
    ax = fig.add_axes([0.335, 0.115, 0.22, 0.30])
    m = tsv(f'{R4}/module_concentration.tsv')
    m = m[m.component == 'c̃'].copy()
    m['name'] = m.gene_set.map(geneset_en)
    m = m.sort_values('auc')
    y = np.arange(len(m))
    ax.hlines(y, 0.5, m.auc, color=GRID, lw=1.2)
    ax.scatter(m.auc, y, s=26, color=[BLUE if a >= 0.5 else ORANGE for a in m.auc], zorder=3, edgecolor='white', linewidth=0.6)
    ax.axvline(0.5, color=GREY, lw=0.6)
    for yy, r in zip(y, m.itertuples()):
        ax.text(1.02, yy, f'n = {r.n_in_universe}', fontsize=FS(5.4), color=INK2, va='center')
    ax.set_yticks(y)
    ax.set_yticklabels(m.name, fontsize=FS(5.8))
    ax.set_xlim(0.28, 1.14)
    ax.set_xticks([0.3, 0.5, 0.7, 0.9])
    ax.set_xlabel('AUC of the gene set in the ranked\nloading (0.5 = no concentration)')
    panel(ax, 'c', 'Gene sets in the loading', 'secondary')
    # d: dataset-level coefficients (mitochondrial datasets: component built without their own group)
    ax = fig.add_axes([0.765, 0.115, 0.215, 0.30])
    e = tsv(f'{EX}/E2_coefficients.tsv')
    e = e[e.dataset.str.startswith('Mouse')].iloc[::-1].reset_index(drop=True)
    for y, r in e.iterrows():
        col = BLUE if 'mito' in r.dataset else ORANGE
        ax.plot([max(r.pi_c_lo, -4), min(r.pi_c_hi, 4)], [y] * 2, color=col, lw=1.3)
        ax.scatter([r.pi_c], [y], s=20, color=col, zorder=3, edgecolor='white', linewidth=0.6)
    zero(ax)
    ax.set_yticks(range(len(e)))
    ax.set_yticklabels([short(d) for d in e.dataset], fontsize=FS(5.8))
    ax.set_xlabel('Coefficient π$_c$ of the\ncommon component')
    ax.set_xlim(-3.9, 2.4)
    ax.legend(handles=[Line2D([], [], marker='o', color=BLUE, ms=4, lw=1.3, label='mitochondrial model (component without its group)'),
                       Line2D([], [], marker='o', color=ORANGE, ms=4, lw=1.3, label='injury model (part of n̂)')],
              loc='upper right', bbox_to_anchor=(1.04, -0.215), fontsize=FS(5.6))
    panel(ax, 'd', 'Coefficient by dataset', 'exploratory')
    save(fig, 'Figure2_mouse_component')


# ====================================================================================================== Figure 3
def forest(ax, y, r, col, filled=True, lw=1.4, s=24, marker='o'):
    ax.plot([r['lower'], r['upper']], [y, y], color=col, lw=lw, solid_capstyle='butt')
    ax.scatter([r['estimate']], [y], s=s, marker=marker, facecolor=col if filled else 'white', edgecolor='white' if filled else col,
               linewidth=0.7 if filled else 1.0, zorder=3)


FIG3B = ['Main analysis', ONE_COMP, '9a', '9b', '9c', '19', '22', '21', '23', '24']


def fig3():
    start('Figure 3')
    fig = plt.figure(figsize=(W, 7.6))
    P = tsv(f'{R4}/predictions.tsv')
    P = P[P.design == '2 成分（主）']
    ax = fig.add_axes([0.36, 0.485, 0.36, 0.468])
    spec = [('2', '2 の個別', '2（GSE18715 を除く。併記）'), ('3', None, None), ('5', '5 の個別', None), ('6', '6 の阻害剤ごと（併記）', None), ('7', None, None)]
    y = 0
    tr = ax.get_yaxis_transform()
    lab = lambda yy, s, **kw: ax.text(-0.03, yy, s, transform=tr, ha='right', va='center', clip_on=False, **kw)
    for pid, sub, extra in spec:
        r = P[P.prediction == pid].iloc[0]
        rd = reading_en(r.verdict)
        forest(ax, y, r, INK, s=34, lw=1.8, marker='D')
        lab(y + 0.12, PRED[pid] + (': three cohorts combined' if pid == '2' else ''), fontsize=FS(6.2), fontweight='bold')
        lab(y - 0.42, f'(prediction {pid})', fontsize=FS(4.9), color=INK2)
        ax.text(1.04, y, rd, transform=tr, fontsize=FS(5.8), va='center', ha='left', fontweight='bold', color=READ_COL[rd], clip_on=False)
        y -= 1
        if extra is not None:
            forest(ax, y, P[P.prediction == extra].iloc[0], INK2, filled=False, marker='D')
            lab(y, 'combined without GSE18715 (two cohorts)', fontsize=FS(5.6))
            y -= 1
        if sub is not None:
            for r in P[P.prediction == sub].itertuples():
                forest(ax, y, dict(estimate=r.estimate, lower=r.lower, upper=r.upper), GREY, lw=1.0, s=14)
                lab(y, TARGET_EN[r.datasets], fontsize=FS(5.6), color=INK2)
                y -= 1
        y -= 0.7
    zero(ax)
    ax.axvline(0.3, color=ORANGE, lw=0.7, ls='--', zorder=0)
    ax.set_xlim(-1.0, 1.6)
    ax.set_ylim(y + 1.0, 0.9)
    ax.set_yticks([])
    ax.spines['left'].set_visible(False)
    ax.set_xticks([-1, -0.5, 0, 0.5, 1, 1.5])
    ax.text(-0.04, 1.008, '0', transform=ax.get_xaxis_transform(), fontsize=FS(5.4), color=INK2, ha='right', va='bottom')
    ax.text(0.34, 1.008, '0.3', transform=ax.get_xaxis_transform(), fontsize=FS(5.4), color=ORANGE, ha='left', va='bottom')
    ax.text(1.04, 1.008, 'reading by the\nregistered rule', transform=ax.transAxes, fontsize=FS(5.2), color=INK2, va='bottom', linespacing=1.1)
    ax.set_xlabel('Coefficient (mouse mito mean = 1)')
    ax.legend(handles=[Line2D([], [], marker='D', color=INK, ms=4.5, lw=1.8, label='main estimate (registered decision)'),
                       Line2D([], [], marker='D', color=INK2, mfc='white', ms=4, lw=1.4, label='companion estimate (registered)'),
                       Line2D([], [], marker='o', color=GREY, ms=3.5, lw=1.0, label='single cohort or inhibitor (reported, no decision)')],
              loc='lower left', bbox_to_anchor=(0.012, 0.392), bbox_transform=fig.transFigure, fontsize=FS(5.6))
    fig.text(0.012, 0.972, 'a  Registered predictions', fontsize=FS(8), fontweight='bold')
    status_tag(fig, 0.014, 0.981, 'pre-specified')
    # b: sensitivity grid, shortened (full grid: Supplementary Figure S2)
    rows = sensitivity_grid()
    keep = [r for k in FIG3B for r in rows if r[0] == k or r[0].split('  ')[0] == k]
    assert len(keep) == len(FIG3B)
    ax = fig.add_axes([0.51, 0.025, 0.48, 0.27])
    draw_grid(ax, keep, fs=5.6)
    grid_legend(ax, loc='lower left', bbox_to_anchor=(0.012, 0.012), bbox_transform=fig.transFigure, ncol=1)
    fig.text(0.012, 0.358, 'b  Registered sensitivity analyses', fontsize=FS(8), fontweight='bold')
    status_tag(fig, 0.014, 0.394, 'pre-specified (sensitivity)')
    fig.text(0.012, 0.340, f'Main analysis and {len(keep) - 1} of the registered analyses;\nall of them are in the Supplementary Materials', fontsize=FS(5.4), color=INK2, va='top')
    save(fig, 'Figure3_predictions_sensitivity')


FIGS = {'1': fig1, '2': fig2, '3': fig3, 'M1': figM1}
if __name__ == '__main__':
    exec(open('figures/make_figures_b.py').read())
    for k in (sys.argv[1:] or list(FIGS)):
        FIGS[k]()
    if not sys.argv[1:]:
        write_sources('figures')
