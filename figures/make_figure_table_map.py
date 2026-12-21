#!/usr/bin/env python3
"""Correspondence between the figures and tables of the paper and the files of this repository, made mechanically from
figures/SOURCES_figures.md, figures/SOURCES_supplementary_figures.md, figures/SOURCES_tables.md and tables/TABLES.md.
Usage (from the repository root): env/venv/bin/python figures/make_figure_table_map.py   -> figures/FIGURE_TABLE_MAP.md"""
import re, os, glob, collections


def sections(path):
    d, cur = collections.OrderedDict(), None
    for l in open(path):
        if l.startswith('## '):
            cur = l[3:].strip(); d[cur] = []
        elif cur and l.startswith('- `'):
            d[cur].append(re.match(r'- `(.+?)`', l).group(1))
    return d


def summary(files):
    """Number of source files and the folders they are in (two path levels, or the file name for a single file)."""
    if len(files) == 1:
        return f'`{files[0]}`'
    dirs = collections.Counter('/'.join(f.split('/')[:3]) if f.startswith('analysis/p4') else '/'.join(f.split('/')[:2]) for f in files)
    return f'{len(files)} files: ' + ', '.join(f'`{k}/` ({v})' if v > 1 or not os.path.isfile(k) else f'`{k}`' for k, v in dirs.items())


rows = []
F = sections('figures/SOURCES_figures.md'); S = sections('figures/SOURCES_supplementary_figures.md'); T = sections('figures/SOURCES_tables.md')
for name, src in list(F.items()) + list(S.items()):
    key = name.replace('Supplementary Figure ', 'FigureS').replace('Figure ', 'Figure')
    key = re.sub(r'^FigureSS', 'FigureS', key)
    out = sorted(glob.glob(f'figures/out/{key}_*.pdf')); assert len(out) == 1, (name, key, out)
    script = '`figures/make_supp.py`' if name.startswith('Supplementary') else '`figures/make_figures.py`' + (' (with `make_figures_b.py`)' if name in ('Figure 4', 'Figure 5', 'Figure 6') else '')
    label = name.replace('Supplementary Figure ', 'Figure ') + (' (Supplementary Methods S1)' if name == 'Figure M1' else '')
    rows.append((label, f'`{out[0][:-4]}` (.pdf, .png, .tiff)', script, summary(src), ('SOURCES_supplementary_figures.md' if name.startswith('Supp') else 'SOURCES_figures.md')))
order = lambda r: (0 if re.match(r'Figure \d', r[0]) else 1 if r[0].startswith('Figure M') else 2, int(re.search(r'\d+', r[0]).group()))
rows.sort(key=order)
TOUT = {'Table 1': '`tables/Table1_datasets.tsv`, `.docx`, `Table1_footnotes.txt`', 'Table 2': '`tables/Table2_model_selection.tsv`, `.docx`', 'Supplementary Table S1': '`tables/TableS1_versions_tags.tsv`',
        'Supplementary Table S2': '`tables/TableS2_gene_sets.tsv`', 'Supplementary Table S3': '`tables/TableS3_sensitivity_all.tsv`', 'Supplementary Table S4': '`tables/TableS4_secondary_dele1_proteome.tsv`',
        'Supplementary Table S5': '`tables/TableS5_model_selection_all.tsv`', 'Supplementary Table S6': '`tables/TableS6_simulation_by_condition.tsv`', 'Supplementary Table S8': '`tables/TableS8_bayes.tsv`', 'Supplementary Table S14': '`tables/TableS14_GSE18715_samples.tsv`', 'Supplementary Table S16': '`tables/TableS16_core_robustness.tsv`', 'Supplementary Table S17': '`tables/TableS17_injury_only_target.tsv`',
        'Supplementary Table S18': '`tables/TableS18a_shared_arrays.tsv`, `tables/TableS18b_prediction5.tsv`, `tables/TableS18c_contrast_correlations.tsv`, `tables/TableS18d_two_series.tsv`'}
T['Supplementary Table S5'] = T['Table 2']                      # written from the same source files as Table 2
trow = {}
for name, out in TOUT.items():
    assert all(os.path.exists(p.strip('` ')) for p in out.split(', ') if p.startswith('`tables/')), name
    trow[name.replace('Supplementary ', '')] = (name.replace('Supplementary ', ''), out, '`figures/make_tables.py`', summary(T[name]), 'SOURCES_tables.md')
POST = {'01_': '`analysis/posthoc/01_rerun_sim.py`, `01_summarize.py`', '02_': '`analysis/posthoc/02_direct_similarity.py`', '04_': '`analysis/posthoc/04_core_vs_rest.py`', '05_': '`analysis/posthoc/05a_effects_mincount.R`, `05_filter_sensitivity.py`',
        '06_': '`analysis/posthoc/06_label_checks.py`', '08_': '`analysis/posthoc/08a_effects_miR133b.R`, `08_miR133b_sensitivity.py`, `08b_mir133b_reads.sh`, `08c_mir133b_count.py`'}
for l in open('tables/TABLES.md'):
    m = re.match(r'\| (Table S\d+)[^|]*\| ([^|]+) \| ([^|]+) \| S', l)
    if m:
        files = m.group(3).strip(); k = re.search(r'(\d\d_)', files).group(1)
        trow[m.group(1)] = (l.split('|')[1].strip(), files, POST[k], 'the result files are the table (post hoc analysis; inputs are described in `analysis/posthoc/RESULTS_posthoc.md`)', 'tables/TABLES.md')
tnames = ['Table 1', 'Table 2'] + [f'Table S{i}' for i in list(range(1, 15)) + [16, 17, 18]]   # no Table S15 is made in this repository; assert set(tnames) == set(trow), set(tnames) ^ set(trow)
L = ['# Figures and tables of the paper and the files of this repository', '',
     'Made by `figures/make_figure_table_map.py` from `figures/SOURCES_figures.md`, `figures/SOURCES_supplementary_figures.md`, `figures/SOURCES_tables.md` and `tables/TABLES.md`. '
     'The complete list of source files of each item, with md5 sums and commits, is in the file named in the last column. Tables M1-M3 of Supplementary Methods S1 are not made in this repository.', '',
     '| Item | Output | Made by | Source data | Full list in |', '|---|---|---|---|---|']
L += ['| ' + ' | '.join(r) + ' |' for r in rows] + ['| ' + ' | '.join(trow[n]) + ' |' for n in tnames]
open('figures/FIGURE_TABLE_MAP.md', 'w').write('\n'.join(L) + '\n'); print('\n'.join(L))
