#!/usr/bin/env python3
"""POST HOC item 12 (prereg/POSTHOC_PLAN.md, version 1.4), section 12-3, comparison 3: records.
For every dataset of tables/dataset_roles.tsv, the sample records of GEO (meta/parsed/<series>.samples.tsv) are compared across
series: sample title, description, BioSample and SRA accessions, and (for the array series whose raw archive was retrieved) the
names of the supplementary files without the GSM prefix. Relations between series (SuperSeries, SubSeries and others) are listed.
Matches are appended to 12a_matches.tsv (comparison 2 is written by 12a_shared_arrays.R); relations go to 12a_series_relations.tsv.
The parsed sample records do not hold the names of supplementary files; for series without a retrieved raw archive the file names
are therefore not compared (title, description and accessions are).
Usage: env/venv/bin/python analysis/posthoc/12a_records.py"""
import os, re, glob, itertools, pandas as pd
OUT = 'analysis/posthoc'; ROLES = pd.read_csv('tables/dataset_roles.tsv', sep='\t', dtype=str).fillna(''); ACC = list(dict.fromkeys(ROLES.accession))
used = set()
for f in glob.glob('analysis/effects/*/X.tsv') + glob.glob('analysis/p4/real/effects/*/X.tsv'): used |= set(pd.read_csv(f, sep='\t', comment='#', dtype=str)['sample'])
FILES = pd.read_csv(f'{OUT}/12a_files.tsv', sep='\t', dtype=str).fillna(''); FILES = FILES[FILES.kind == 'CEL']
rows = []; rel = []; have = []; missing = []
for a in ACC:
    p = f'meta/parsed/{a}.samples.tsv'
    if not os.path.exists(p): missing.append(a); continue
    have.append(a); S = pd.read_csv(p, sep='\t', dtype=str, quoting=3).fillna('')
    for r in S.itertuples():
        f = r.fields; d = re.search(r'description=([^;]*)', f); desc = d.group(1).split('|')[0].strip() if d else ''
        acc = re.findall(r'(SAM[NEAD]+\d+|SR[XRS]\d+|ER[XRS]\d+)', f)
        rows.append(dict(series=a, gsm=r.gsm, title=r.title.strip(), description=desc, accessions=';'.join(sorted(set(acc))), used=r.gsm in used))
    for l in open(f'meta/parsed/{a}.series.txt', encoding='utf-8', errors='replace'):
        if l.startswith('Series_relation:') and not re.search(r'BioProject|SRA:', l): rel.append(dict(series=a, relation=l.split(':', 1)[1].strip()))
R = pd.DataFrame(rows); M = []
def add(kind, key, x, y): M.append(dict(comparison='3 (records)', platform='', series_1=x.series, gsm_1=x.gsm, item_1=key, series_2=y.series, gsm_2=y.gsm, item_2=key, matched_on=kind, used_in_analysis_1=bool(x.used), used_in_analysis_2=bool(y.used),
                                        among_the_22_pairs=False))
for kind, col in (('sample title', 'title'), ('description', 'description')):
    for key, g in R[R[col] != ''].groupby(col):
        if g.series.nunique() > 1:
            for x, y in itertools.combinations(list(g.itertuples()), 2):
                if x.series != y.series: add(kind, key, x, y)
A = R[R.accessions != ''].assign(acc=lambda d: d.accessions.str.split(';')).explode('acc')
for key, g in A.groupby('acc'):
    if g.series.nunique() > 1:
        for x, y in itertools.combinations(list(g.itertuples()), 2):
            if x.series != y.series: add('BioSample or SRA accession', key, x, y)
FILES['gsm'] = FILES.file.str.extract(r'^(GSM\d+)')[0]; FILES['name'] = FILES.file.str.replace(r'^GSM\d+_?', '', regex=True).str.replace(r'\.cel(\.gz)?$', '', regex=True, case=False); FILES['used'] = FILES.gsm.isin(used)
for key, g in FILES[FILES.name != ''].groupby('name'):
    if g.series.nunique() > 1:
        for x, y in itertools.combinations(list(g.itertuples()), 2):
            if x.series != y.series: add('name of the supplementary file (without the GSM prefix)', key, x, y)
# RNA-seq datasets quantified here (also those without a parsed GEO record): run accessions of the pipeline manifests, across datasets
MAN = {'CRA022003': 'CRA022003', 'GSE132234': 'GSE132234_main12', 'GSE156267': 'GSE156267', 'GSE198229': 'GSE198229', 'GSE199201': 'GSE199201', 'GSE217928': 'GSE217928', 'GSE221210': 'GSE221210', 'GSE224780': 'GSE224780',
       'GSE273310': 'GSE273310_muscle', 'GSE330085': 'GSE330085', 'PRJEB73353': 'PRJEB73353'}
runs = pd.concat([pd.read_csv(f'pipeline/manifests/{f}.tsv', sep='\t', dtype=str).assign(series=a)[['series', 'run']] for a, f in MAN.items()]).drop_duplicates(); n_runs = len(runs)
for key, g in runs.groupby('run'):
    if g.series.nunique() > 1:
        for x, y in itertools.combinations(list(g.itertuples()), 2): M.append(dict(comparison='3 (records)', platform='', series_1=x.series, gsm_1='', item_1=key, series_2=y.series, gsm_2='', item_2=key, matched_on='run accession in the pipeline manifests', used_in_analysis_1=True, used_in_analysis_2=True, among_the_22_pairs=False))
M = pd.DataFrame(M, columns=['comparison', 'platform', 'series_1', 'gsm_1', 'item_1', 'series_2', 'gsm_2', 'item_2', 'matched_on', 'used_in_analysis_1', 'used_in_analysis_2', 'among_the_22_pairs'])
pair22 = pd.read_csv(f'{OUT}/12a_pairs.tsv', sep='\t', dtype=str); pair22 = pair22[pair22.kind == 'same name']; P22 = set(zip(pair22.gsm_GSE38417, pair22.gsm_GSE109178))
M['among_the_22_pairs'] = [((a, b) in P22) or ((b, a) in P22) for a, b in zip(M.gsm_1, M.gsm_2)]
old = pd.read_csv(f'{OUT}/12a_matches.tsv', sep='\t', dtype=str); old = old[old.comparison.str.startswith('2')]
pd.concat([old, M.astype(str)]).to_csv(f'{OUT}/12a_matches.tsv', sep='\t', index=False)
pd.DataFrame(rel, columns=['series', 'relation']).to_csv(f'{OUT}/12a_series_relations.tsv', sep='\t', index=False)
print('run accessions in the manifests of', len(MAN), 'datasets:', n_runs); print('series with sample records:', len(have), '| without (not GEO or not parsed):', missing); print('samples compared:', len(R), '| used in the analysis:', int(R.used.sum()))
print(M.groupby(['matched_on', 'among_the_22_pairs']).size().to_string()); o = M[~M.among_the_22_pairs]
print('matches outside the 22 pairs:', len(o)); print(o.groupby(['series_1', 'series_2', 'matched_on', 'used_in_analysis_1', 'used_in_analysis_2']).size().to_string() if len(o) else '')
print(o.head(30).to_string(index=False) if len(o) else ''); print(pd.DataFrame(rel).to_string(index=False))
