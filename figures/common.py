"""Shared style and helpers for the figures and tables (revision 3, instruction v15: numbering and wording for submission).
All numbers are read from result files; nothing is typed in by hand. Every file read through src()/tsv() is recorded and
written to figures/SOURCES_figures.md or figures/SOURCES_tables.md with its md5 and the commit in which it last changed."""
import hashlib, subprocess, os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

OUT = 'figures/out'
W = 6.69            # 17 cm, full width of a main figure (inches)
MAXH = 9.05         # 23 cm
R4 = 'analysis/p4/real/results'
EX = 'analysis/exploratory/results'

# ---- colours. Blue / orange / aqua are the three categorical slots of the reference palette that stay separable for
#      all pairs under protan and deutan simulation; purple and yellow are separated from them by lightness as well as hue.
BLUE, ORANGE, AQUA = '#2a78d6', '#eb6834', '#1baf7a'
PURPLE, YELLOW = '#4a2377', '#f2c230'
INK, INK2, GRID, GREY, LIGHT, NA_GREY = '#0b0b0b', '#52514e', '#d9d8d3', '#8a8983', '#f0efec', '#e9e8e4'
PALE_BLUE, PALE_ORANGE, PALE_AQUA = '#cde2fb', '#fbd9cb', '#cdeee0'
DIV = LinearSegmentedColormap.from_list('div', ['#104281', '#5598e7', LIGHT, '#ec835a', '#a32222'])

# ---- size of the text and status tags (instruction v24). Both are set here, in one place, for every figure.
#      FONT_SCALE multiplies every font size (the rcParams below and every size given in the scripts, through FS());
#      after scaling, no text is smaller than MIN_FONT points (mathtext subscripts are drawn at 70% of their text).
#      SHOW_STATUS_TAG = True draws the status tag of a panel (PRE-SPECIFIED, SECONDARY, POST HOC, EXPLORATORY, SIMULATION)
#      under its title again; the status of each panel stays recorded in the code (tag=... and status_tag(...)).
FONT_SCALE = 1.15
MIN_FONT = 5.5
SHOW_STATUS_TAG = False
# DPI: resolution of the PNG and TIFF files (instruction v26: 600 dpi; the PDF is vector, and the figure size in inches is unchanged).
DPI = 600


def FS(x):
    """Font size in points as drawn: the size written in the code times FONT_SCALE, not below MIN_FONT."""
    return max(float(x) * FONT_SCALE, MIN_FONT)


plt.rcParams.update({
    'font.family': 'Helvetica', 'font.size': FS(7), 'axes.titlesize': FS(8), 'axes.labelsize': FS(7), 'xtick.labelsize': FS(6.5),
    'ytick.labelsize': FS(6.5), 'legend.fontsize': FS(6.2), 'axes.linewidth': 0.6, 'axes.edgecolor': INK2,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
    'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42, 'ps.fonttype': 42,
    'legend.frameon': False, 'axes.titleweight': 'bold', 'axes.titlelocation': 'left', 'figure.dpi': 150,
    'savefig.dpi': DPI, 'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2,
    'mathtext.fontset': 'custom', 'mathtext.rm': 'Helvetica', 'mathtext.it': 'Helvetica:italic',
    'mathtext.bf': 'Helvetica:bold'})

# ---- provenance
SOURCES = {}
_cur = [None]


def start(fig_id):
    _cur[0] = fig_id
    SOURCES[fig_id] = []


def src(path):
    if path not in SOURCES[_cur[0]]:
        SOURCES[_cur[0]].append(path)
    return path


def tsv(path, **kw):
    return pd.read_csv(src(path), sep='\t', **kw)


def save(fig, name, main=True):
    """PDF, 600-dpi PNG and 600-dpi TIFF (DPI) at the exact figure size (no cropping), so that the printed size is known."""
    w, h = fig.get_size_inches()
    if main:
        assert w <= W + 1e-6 and h <= MAXH + 1e-6, (name, w, h)
    fig.savefig(f'{OUT}/{name}.pdf')
    fig.savefig(f'{OUT}/{name}.png', dpi=DPI)
    fig.savefig(f'{OUT}/{name}.tiff', dpi=DPI, pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(fig)
    print(f'wrote {name}  ({w * 2.54:.1f} x {h * 2.54:.1f} cm)')


TAG_DARK = ('pre-specified', 'pre-specified (sensitivity)')


def status_tag(fig, x, y, tag):
    """Status tag at a position of the figure (panels whose title is drawn with fig.text). Drawn only if SHOW_STATUS_TAG."""
    if SHOW_STATUS_TAG:
        fig.text(x, y, tag.upper(), fontsize=FS(5.0), color='white', bbox=dict(boxstyle='round,pad=0.25', fc=INK2 if tag in TAG_DARK else GREY, ec='none'))


def tagbox(ax, tag, x=0.0, dy=5, xycoords='axes fraction', dx=1):
    if not SHOW_STATUS_TAG:
        return
    ax.annotate(tag.upper(), xy=(x, 1), xycoords=xycoords, xytext=(dx, dy), textcoords='offset points', ha='left',
                va='bottom', fontsize=FS(5.0), color='white', annotation_clip=False,
                bbox=dict(boxstyle='round,pad=0.25', fc=INK2 if tag in TAG_DARK else GREY, ec='none'))


def panel(ax, letter, title='', tag=None, x=0.0, pad=None):
    """Panel letter and title; tag states the status of the panel:
    pre-specified | secondary | post hoc | exploratory | simulation | quality control."""
    shown = bool(tag) and SHOW_STATUS_TAG
    if tag and not shown:
        pad = None                      # the extra room above the axes was for the tag
    ax.set_title(f'{letter}  {title}'.strip(), loc='left', pad=(15 if shown else 6) if pad is None else pad, x=x)
    if shown:
        tagbox(ax, tag, x=x, dy=(pad - 10) if pad else 5)


def zero(ax, x=0, vertical=True, **kw):
    f = ax.axvline if vertical else ax.axhline
    f(x, color=kw.pop('color', GREY), lw=kw.pop('lw', 0.6), ls=kw.pop('ls', '-'), zorder=0, **kw)


def gene(s):
    """Italic gene symbol inside a text string (mathtext)."""
    return r'$\mathit{' + s.replace('-', r'\mathrm{-}') + '}$'


def write_sources(which):
    head = subprocess.run(['git', 'rev-parse', 'HEAD'], capture_output=True, text=True).stdout.strip()
    L = [f'# Source files of the {which}', '',
         'Generated by `figures/make_figures.py`, `figures/make_supp.py` and `figures/make_tables.py` (revision 3). '
         f'Commit of the working tree at generation: `{head}`. The Phase 4 result files are those of tag '
         '`phase4-results-v1.2`; files under `analysis/exploratory/` were added after the decisions.', '']
    if 'figures' in which:
        L[-1:-1] = [f'Output: PDF (vector), PNG and TIFF (LZW) at {DPI} dpi, at the figure size in inches set in the scripts (instruction v26; 300 dpi before).']
    for k, v in SOURCES.items():
        L += [f'## {k}', '']
        for p in v:
            c = subprocess.run(['git', 'log', '-1', '--format=%h', '--', p], capture_output=True, text=True).stdout.strip()
            md5 = hashlib.md5(open(p, 'rb').read()).hexdigest()
            L.append(f'- `{p}` (md5 `{md5}`, last changed in commit `{c or "this commit (new file)"}`)')
        L.append('')
    open(f'figures/SOURCES_{which.replace(" ", "_")}.md', 'w').write('\n'.join(L))


# ---- names of the predictions, as in the text (the registered number is shown small, in parentheses; REG_NUMBER = False
#      removes the number from every figure)
REG_NUMBER = True
PRED = {'1': 'Leave-one-group-out', '2': 'Conservation in patients',
        '3': 'Mitochondrial myopathy vs dystrophy', '5': 'Positive control, DMD',
        '6': 'Positive control, myotubes', '7': 'Negative control, exercise'}
PRED_SHORT = {'2': 'Conservation\nin patients', '3': 'Myopathy vs\ndystrophy',
              '5': 'Pos. control,\nDMD', '6': 'Pos. control,\nmyotubes', '7': 'Neg. control,\nexercise'}


def pred_head(ax, x, y, p, fs=5.6, short=True, below=False, transform=None):
    """Prediction name with the registered number in smaller type underneath. below=False: the block sits above
    (x, y); below=True: it hangs under (x, y)."""
    tr = transform or ax.transData
    name = PRED_SHORT[p] if short else PRED[p]
    nl = name.count('\n') + 1
    small = fs - 1.1
    kw = dict(xycoords=tr, textcoords='offset points', ha='center', annotation_clip=False, linespacing=1.15)
    if not REG_NUMBER:
        ax.annotate(name, (x, y), xytext=(0, 0), va='top' if below else 'bottom', fontsize=FS(fs), **kw)
    elif below:
        ax.annotate(name, (x, y), xytext=(0, 0), va='top', fontsize=FS(fs), **kw)
        ax.annotate(f'(prediction {p})', (x, y), xytext=(0, -(nl * FS(fs) * 1.2 + 1.5)), va='top', fontsize=FS(small), color=INK2, **kw)
    else:
        ax.annotate(f'(prediction {p})', (x, y), xytext=(0, 0), va='bottom', fontsize=FS(small), color=INK2, **kw)
        ax.annotate(name, (x, y), xytext=(0, FS(small) * 1.25 + 1), va='bottom', fontsize=FS(fs), **kw)


# ---- readings by the registered rule
READ_COL = {'supported': BLUE, 'met': BLUE, 'no effect of meaningful size': PURPLE, 'inconclusive': YELLOW,
            'not met': ORANGE, '': NA_GREY}
READ_TXT = {'supported': 'white', 'met': 'white', 'no effect of meaningful size': 'white', 'inconclusive': INK,
            'not met': 'white', '': GREY}


def reading_en(v):
    v = str(v)
    for k, e in (('支持', 'supported'), ('意味のある', 'no effect of meaningful size'), ('判定できない', 'inconclusive'),
                 ('成立', 'met'), ('不成立', 'not met')):
        if v.startswith(k):
            return e
    return ''


# ---- gene sets
GENESET_EN = {
    'Quirós 2017 の 59': 'Mito. stress response (Quirós 2017)',
    'Reactome R-HSA-380994': 'ATF4 targets (Reactome R-HSA-380994)',
    'Lin 2024 腓腹筋 98': 'DELE1-dependent, gastrocnemius (Lin 2024)',
    'Lin 2024 前脛骨筋 92': 'DELE1-dependent, tibialis ant. (Lin 2024)',
    'Lin 2024 共通 69': 'DELE1-dependent, both muscles (Lin 2024)',
    'OXPHOS': 'OXPHOS (MitoCarta3.0)', 'ミトコンドリア翻訳': 'Mitochondrial translation (MitoCarta3.0)',
    '一炭素代謝': 'One-carbon metabolism (MitoCarta3.0)', 'アミノ酸代謝': 'Amino-acid metabolism (Reactome)',
    'タンパク質恒常性': 'Unfolded protein response (Hallmark)', '炎症': 'Inflammatory response (Hallmark)',
    '線維化': 'Epithelial-mesenchymal transition (Hallmark)', '筋再生': 'Myogenesis (Hallmark)'}


def geneset_en(s):
    for k, v in GENESET_EN.items():
        if s.startswith(k):
            return v
    raise KeyError(s)


SET_SHORT = {'ISRmt (Quiros 2017, 59)': 'Mito. stress response', 'DELE1-dependent (Lin 2024, union)': 'DELE1-dependent',
             'OXPHOS (MitoCarta3.0)': 'OXPHOS', 'Mitochondrial translation (MitoCarta3.0)': 'Mito. translation',
             'Amino-acid metabolism (Reactome R-HSA-71291)': 'Amino-acid metabolism',
             'One-carbon metabolism (MitoCarta3.0)': 'One-carbon metabolism',
             'Rest (in none of the six sets)': 'All other genes'}

# ---- datasets
TARGET_EN = {
    'GSE43698_mito': 'GSE43698 (TK2, mtDNA deletion)', 'GSE129811_0m': 'GSE129811 (TWNK, mtDNA deletion)',
    'GSE18715': 'GSE18715 (POLG)', 'GSE1462': 'GSE1462 (mtDNA mutations)',
    'GSE42986_muscle': 'GSE42986 (mixed mito. disease)', 'GSE43698_internal': 'GSE43698 mito vs dystrophy',
    'GSE6011_DMD': 'GSE6011 (DMD)', 'GSE38417_DMD': 'GSE38417 (DMD)', 'GSE109178_DMD': 'GSE109178 (DMD)',
    'GSE132234_3inhibitors': 'Myotubes, 3 inhibitors pooled', 'GSE132234_piericidin': 'Piericidin',
    'GSE132234_antimycin': 'Antimycin', 'GSE132234_oligomycin': 'Oligomycin',
    'GSE221210_steady': 'Exercise training (GSE221210)'}

GROUPS5 = ['mouse mitochondrial', 'mouse injury models', 'human mitochondrial', 'human dystrophy', 'controls']
# The 16 rows of the main figures and Table 2, in the common order:
# (group, tag in indicator_genes.tsv, dataset label in the exploratory files, row label, two-line label, species)
ROWS16 = [
    (0, 'GSE273310', 'Mouse mito (leave-one-out): Chchd10 GSE273310', 'Chchd10 G58R (GSE273310)', 'Chchd10\nGSE273310', 'm'),
    (0, 'GSE224780', 'Mouse mito (leave-one-out): Cox10 GSE224780', 'Cox10 knockout (GSE224780)', 'Cox10\nGSE224780', 'm'),
    (0, 'GSE199201', 'Mouse mito (leave-one-out): Twinkle GSE199201', 'Twinkle K320E (GSE199201)', 'Twinkle\nGSE199201', 'm'),
    (0, 'GSE18119', 'Mouse mito (leave-one-out): Twinkle GSE18119', 'Twinkle Deletor (GSE18119)', 'Twinkle\nGSE18119', 'm'),
    (0, 'CRA022003', 'Mouse mito (leave-one-out): Polg CRA022003', 'Polg, muscle-specific (CRA022003)', 'Polg\nCRA022003', 'm'),
    (0, 'GSE21189', 'Mouse mito (leave-one-out): Polg GSE21189', 'Polg D257A mutator (GSE21189)', 'Polg\nGSE21189', 'm'),
    (1, 'GSE156267_regrouped', 'Mouse non-primary: mdx (regrouped) GSE156267', 'mdx (GSE156267)', 'mdx\nGSE156267', 'm'),
    (1, 'GSE217928', 'Mouse non-primary: denervation GSE217928', 'Denervation (GSE217928)', 'Denervation\nGSE217928', 'm'),
    (1, 'GSE330085', 'Mouse non-primary: C26 cachexia GSE330085', 'C26 cachexia (GSE330085)', 'C26\nGSE330085', 'm'),
    (2, 'GSE43698_mito', 'Human mito: GSE43698 (TK2 + mtDNA deletion vs control)', 'TK2, mtDNA deletion (GSE43698)', 'TK2, del.\nGSE43698', 'h'),
    (2, 'GSE129811_0m', 'Human mito: GSE129811 (0 months)', 'TWNK, mtDNA deletion (GSE129811)', 'TWNK, del.\nGSE129811', 'h'),
    (2, 'GSE18715', 'Human mito: GSE18715 (POLG)', 'POLG (GSE18715)', 'POLG\nGSE18715', 'h'),
    (3, 'GSE43698_dystrophy', 'Human dystrophy: GSE43698 dystrophies vs control', 'Dystrophies (GSE43698)', 'Dystrophies\nGSE43698', 'h'),
    (3, 'GSE109178_DMD', 'Human dystrophy: GSE109178 DMD', 'DMD (GSE109178)', 'DMD\nGSE109178', 'h'),
    (4, 'GSE132234_3inhibitors', 'Myotubes: 3 inhibitors pooled', 'Myotubes, 3 inhibitors (GSE132234)', 'Myotubes\nGSE132234', 'm'),
    (4, 'GSE221210_steady', 'Exercise training: GSE221210', 'Exercise training (GSE221210)', 'Exercise\nGSE221210', 'm')]
ROWS16 = pd.DataFrame(ROWS16, columns=['group', 'tag', 'elabel', 'label', 'label2', 'species'])
GROUP_COL = {0: BLUE, 1: ORANGE, 2: BLUE, 3: ORANGE, 4: AQUA}
GROUP_MARK = {0: 'o', 1: 'o', 2: 's', 3: 's', 4: '^'}

# labels of every dataset of the exploratory files (supplementary figures with all rows)
CLASSES = [('mouse mito, leave-one-out', 'mouse mitochondrial'), ('mouse non-primary (used to build n-hat)', 'mouse injury models'),
           ('human mito (prediction 2)', 'human mitochondrial'), ('human mito (sensitivity 6)', 'human mitochondrial, added cohorts'),
           ('human internal contrast (prediction 3)', 'human internal contrast'), ('human dystrophy', 'human dystrophy'),
           ('human other non-primary', 'human, other non-mitochondrial muscle disease'), ('myotubes (prediction 6)', 'myotubes'),
           ('exercise (prediction 7)', 'exercise')]


def short(d):
    for a, b in (('Human mito: ', ''), ('Human mito (extra): ', ''), ('Human internal contrast: ', ''), ('Human dystrophy: ', ''),
                 ('Human non-primary: ', ''), ('Mouse mito (leave-one-out): ', ''), ('Mouse non-primary: ', ''),
                 ('Exercise training: ', 'Exercise training '), (' (TK2 + mtDNA deletion vs control)', ' mito vs control'),
                 (' dystrophies vs control', ' dystrophies vs control'), (' (regrouped)', ''), ('Polg CRA022003', 'Polg (muscle) CRA022003')):
        d = d.replace(a, b)
    return d


# ---- registered sensitivity analyses (numbers as in the preregistration; a/b/c where one number has several variants)
SENS_EN = {
    '主解析': 'Main analysis',
    '1 Chchd10 のグループを外す': '1  Without the Chchd10 group',
    '2 RNA-seq だけ（アレイ 2 件を外す）': '2  RNA-seq only (2 arrays removed)',
    '3 グループ内を精度で重みづけた平均': '3  Precision-weighted mean within groups',
    '4 GSE198229 を 5 つめのグループに': '4a  GSE198229 as a 5th group',
    '4 同、ANT1 欠損を除く': '4b  Same, without Ant1 knockout',
    '5 Dele1 の接合型を共変量に': '5  Dele1 zygosity as covariate',
    '7 G_Control_Rep2 を除く': '7a  Without G_Control_Rep2 (GSM8425968)',
    '7 GSM5966620 を除く': '7b  Without GSM5966620',
    '8 性染色体の遺伝子を除く': '8  Without sex-chromosome genes',
    '9 n̂ を除神経だけで': '9a  n̂ from denervation only',
    '9 n̂ を mdx（組み直し）だけで': '9b  n̂ from mdx only',
    '9 n̂ を C26 だけで': '9c  n̂ from C26 only',
    '10 GSE273310 を Dataset EV7 のカウントで': '10  GSE273310 from authors\' counts',
    '13 GSE21189 を Polg から外す': '13  Without GSE21189',
    '14a GSE224780 の 100 万未満の対照 4 本を除く': '14a  GSE224780 without 4 low-depth controls',
    '14b Cox10 のグループを外す': '14b  Without the Cox10 group',
    '14c GSE224780 を共通の深度に間引く': '14c  GSE224780 thinned to common depth',
    '15 GSE132234 を著者のカウント表で／GSE221210 の急性運動の実験の対照どうし': '15  Myotubes: authors\' counts / exercise: 2nd cohort',
    '16 GSE224780 の遺伝子を旧基準で絞る': '16  GSE224780 genes by earlier criterion',
    '17 PRJEB73353 を Twinkle に入れる': '17  PRJEB73353 added to Twinkle',
    '18 n̂ を mdx（組み直し）と除神経の 2 モデルで': '18  n̂ from mdx and denervation',
    '19 GSE156267 を外す（n̂ は除神経と C26）': '19  Without GSE156267 (mdx)',
    '21 内部対比のジストロフィー側から CMD 3 例を外す（11 例）': '21  Myopathy vs dystrophy without 3 CMD',
    '22 GSE43698 で登録の性別を共変量に': '22  GSE43698: registered sex as covariate',
    '23 GSE43698 から性別の食い違う 5 本を除く': '23  GSE43698 without 5 sex-discordant samples',
    '24 GSE43698 から GSM1068575 だけを除く': '24  GSE43698 without GSM1068575'}
ONE_COMP = '20  One-component design'


def sensitivity_grid():
    """Rows (name, table of readings) of the sensitivity grid: main analysis, registered analyses in order, with the
    one-component design (no. 20, stored in predictions.tsv) inserted before no. 21."""
    A = tsv(f'{R4}/sensitivity_predictions.tsv')
    A = A[(A.design == '2 成分（主）') & A.prediction.isin(['2', '3', '5', '6', '7'])]
    one = tsv(f'{R4}/predictions.tsv')
    one = one[(one.design != '2 成分（主）') & one.prediction.isin(['2', '3', '6', '7'])]
    rows = [(SENS_EN[a], A[A.analysis == a]) for a in dict.fromkeys(A.analysis)]
    i = next(i for i, r in enumerate(rows) if r[0].startswith('21'))
    rows.insert(i, (ONE_COMP, one))
    return rows


def draw_grid(ax, rows, preds=('2', '3', '5', '6', '7'), fs=5.6):
    for i, (name, d) in enumerate(rows):
        for j, p in enumerate(preds):
            x = d[d.prediction == p]
            if not len(x) or not np.isfinite(x.estimate.iloc[0]):
                ax.add_patch(plt.Rectangle((j, i), 1, 1, fc=NA_GREY, ec='white', lw=1.2))
                continue
            rd = reading_en(x.verdict.iloc[0])
            ax.add_patch(plt.Rectangle((j, i), 1, 1, fc=READ_COL[rd], ec='white', lw=1.2))
            ax.text(j + 0.5, i + 0.5, num(f'{x.estimate.iloc[0]:.2f}'), ha='center', va='center', fontsize=FS(fs), color=READ_TXT[rd])
    ax.set_xlim(0, len(preds))
    ax.set_ylim(len(rows), 0)
    ax.set_xticks([])
    ax.set_yticks(np.arange(len(rows)) + 0.5)
    ax.set_yticklabels([r[0] for r in rows], fontsize=FS(fs))
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.get_yticklabels()[0].set_fontweight('bold')
    for j, p in enumerate(preds):
        pred_head(ax, j + 0.5, -0.25, p, fs=fs - 0.2)


def grid_legend(ax, **kw):
    from matplotlib.patches import Patch
    h = [Patch(fc=BLUE, label='supported / met'), Patch(fc=PURPLE, label='no effect of meaningful size'),
         Patch(fc=YELLOW, label='inconclusive'), Patch(fc=ORANGE, label='not met'),
         Patch(fc=NA_GREY, label='not applicable (analysis does\nnot change this estimate)')]
    return ax.legend(handles=h, fontsize=FS(5.6), handlelength=1.2, title='Reading by the registered rule\n(numbers: point estimates)',
                     title_fontsize=FS(5.6), alignment='left', **kw)


def num(s):
    """A formatted number as it is drawn in a figure: the minus sign is U+2212, as on the axis ticks and in the text of the
    paper. Only for strings that hold a number; names and accessions keep their hyphens."""
    return str(s).replace('-', '\u2212')


def count(n):
    """A count as written in the paper: no comma for four digits (9599), comma from five digits (10,230)."""
    n = int(n)
    return f'{n:,}' if n >= 10000 else str(n)


def unsigned_zero(s):
    """'-0.00', '+0.0' and the like are written without a sign (a value that rounds to zero has no direction)."""
    return s.lstrip('+-') if float(s) == 0 else s


def heat(ax, M, vmax, fmt='{:.2f}', star=None, fs=5.0):
    im = ax.imshow(M.values, cmap=DIV, vmin=-vmax, vmax=vmax, aspect='auto')
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M.values[i, j]
            if np.isnan(v):
                ax.text(j, i, '·', ha='center', va='center', fontsize=FS(fs), color=GREY)
                continue
            s = num(unsigned_zero(fmt.format(v))) + ('*' if star is not None and star.values[i, j] else '')
            ax.text(j, i, s, ha='center', va='center', fontsize=FS(fs), color='white' if abs(v) > 0.62 * vmax else INK)
    ax.set_xticks(range(M.shape[1]))
    ax.set_yticks(range(M.shape[0]))
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks(np.arange(-.5, M.shape[1]), minor=True)
    ax.set_yticks(np.arange(-.5, M.shape[0]), minor=True)
    ax.grid(which='minor', color='white', lw=0.8)
    ax.tick_params(which='minor', length=0)
    return im


def group_lines(ax, groups, horizontal=True, **kw):
    """Separator lines between consecutive groups of rows (or columns)."""
    g = list(groups)
    for i in range(1, len(g)):
        if g[i] != g[i - 1]:
            (ax.axhline if horizontal else ax.axvline)(i - 0.5, color=kw.get('color', INK2), lw=kw.get('lw', 0.7))
