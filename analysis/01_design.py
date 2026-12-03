#!/usr/bin/env python3
"""Phase 3: 推定用のマウスの RNA-seq 8 件の、対比の表（試料、群、性別）を台帳と定量の記録から作る。発現値は読まない。
出力: analysis/design.tsv。使い方: env/venv/bin/python analysis/01_design.py"""
import pandas as pd
S = pd.read_csv('ledger/samples.tsv', sep='\t', dtype=str, keep_default_na=False); rows = []
def qc(ds): return pd.read_csv(f'pipeline/qc/{ds}_qc.tsv', sep='\t', dtype=str, keep_default_na=False).set_index('run')
def man(name): return pd.read_csv(f'pipeline/manifests/{name}.tsv', sep='\t', dtype=str, keep_default_na=False)
def add(ds, group_name, counts, run, sample, grp, sex, sex_src, note=''): rows.append(dict(dataset=ds, group_name=group_name, counts=counts, run=run, sample=sample, condition=grp, sex=sex, sex_source=sex_src, note=note))
def from_ledger(ds, group_name, manifest, counts, case, ctrl, flt=lambda r: True, sex_override={}):
    led = S[S.gse == ds].set_index('gsm'); q = qc(manifest)
    for r in man(manifest).itertuples():
        if r.gsm not in led.index: continue
        l = led.loc[r.gsm]
        if not flt(l): continue
        g = 'case' if l.group in case else 'ctrl' if l.group in ctrl else None
        if g is None: continue
        if r.gsm in sex_override: sex, src = sex_override[r.gsm], 'reads（登録と逆。事前登録 4 節）'
        elif l.sex in ('male', 'female'): sex, src = l.sex, 'registered'
        else: sex, src = q.loc[r.run, 'sex_from_reads'], 'reads（登録なし）'
        add(ds, group_name, counts, r.run, r.gsm, g, sex, src, l.group)
from_ledger('GSE273310', 'Chchd10', 'GSE273310_muscle', 'length_scaled', {'Chchd10 G58R/+; Dele1+'}, {'Chchd10+/+; Dele1+'}, lambda l: l.muscle_name == 'Gastrocnemius')
from_ledger('GSE224780', 'Cox10', 'GSE224780', 'numreads', {'Cox10 KO'}, {'Ctrl'})
from_ledger('GSE199201', 'Twinkle', 'GSE199201', 'length_scaled', {'K320E-skm'}, {'wild-type'}, sex_override={'GSM5966620': 'female'})
from_ledger('GSE156267', 'non_primary:mdx', 'GSE156267', 'length_scaled', {'mdx-/-'}, {'Wild Type'})
from_ledger('GSE217928', 'non_primary:denervation', 'GSE217928', 'length_scaled', {'DEN_whole'}, {'sham_whole'})
from_ledger('GSE330085', 'non_primary:C26', 'GSE330085', 'length_scaled', {'C26 pre-cachexia'}, {'sham'})
q = qc('PRJEB73353')
for r in man('PRJEB73353_QF').itertuples():   # 遺伝子型は提出ファイル名に従う
    add('PRJEB73353', 'Twinkle', 'numreads', r.run, r.submitted_file, 'case' if r.submitted_file.startswith('Del_') else 'ctrl', q.loc[r.run, 'sex_from_reads'], 'reads（登録なし）', r.submitted_file)
q = qc('CRA022003')
for r in man('CRA022003').itertuples():
    t = r.title.lower(); add('CRA022003', 'Polg', 'length_scaled', r.run, r.title, 'case' if 'mut' in t else 'ctrl', q.loc[r.run, 'sex_from_reads'], 'reads（登録なし）', r.title)
d = pd.DataFrame(rows)
t = man('GSE273310_muscle').set_index('run').title; d['column'] = [t[r] if ds == 'GSE273310' else r for ds, r in zip(d.dataset, d.run)]   # GSE273310 の遺伝子単位の表は列名が試料名
d.to_csv('analysis/design.tsv', sep='\t', index=False)
print(d.groupby(['dataset', 'group_name', 'condition', 'sex']).size().unstack(fill_value=0).to_string()); print(d.groupby('dataset').note.unique().to_string())
