#!/usr/bin/env python3
"""Phase 3（推定の前の確認）: 解析に使う遺伝子の集合（全グループの共通部分）と、遺伝子集合ごとに残った数。発現値は読まない（02_filter.R の合否だけを使う）。
集合（第 1.1 版）: (a) 主の推定に使う RNA-seq 7 件（PRJEB73353 以外）すべてで filterByExpr を通る、(b) アレイ（Mouse430_2）で測られている（プローブセットが Ensembl の遺伝子に対応する）。
モジュールは事前登録 12.2 節の表で最初に挙げた集合を使う（筋萎縮は対応する集合がないので作らない）。
出力: analysis/genes/universe.tsv、analysis/genes/gene_set_retention.tsv、analysis/genes/modules.tsv。使い方: env/venv/bin/python analysis/03_gene_universe.py"""
import pandas as pd, numpy as np, re
D = pd.read_csv('analysis/design.tsv', sep='\t'); alld = list(dict.fromkeys(D.dataset)); SENS = ['PRJEB73353']; dss = [d for d in alld if d not in SENS]   # 第 1.1 版: PRJEB73353 は主の推定から外す
tx = pd.read_csv('pipeline/ref/gencode_M39/tx2gene.tsv', sep='\t', header=None, usecols=[1, 2], names=['gene_id', 'symbol']).drop_duplicates('gene_id'); tx['ens'] = tx.gene_id.str.split('.').str[0]
P = {ds: set(open(f'analysis/genes/filter_{ds}.txt').read().split()) for ds in alld}
arr = set(pd.read_csv('analysis/genes/mouse4302_probe_gene.tsv', sep='\t').ENSEMBL.dropna())
tx['array'] = tx.ens.isin(arr)
for ds in alld: tx[ds] = tx.gene_id.isin(P[ds])
tx['rnaseq_all'] = tx[dss].all(axis=1); tx['universe'] = tx.rnaseq_all & tx.array; tx['universe_with_PRJEB73353'] = tx[alld].all(axis=1) & tx.array
H = pd.read_csv('meta/orthologs/mouse_human_homologies_e116.tsv', sep='\t'); one = H[H.homology_type == 'ortholog_one2one'].drop_duplicates('gene_stable_id').set_index('gene_stable_id').homology_gene_stable_id
tx['human_ens'] = tx.ens.map(one); HG = pd.read_csv('meta/gene_sets/modules/hgnc_complete_set.txt', sep='\t', dtype=str, usecols=['symbol', 'status', 'ensembl_gene_id', 'prev_symbol', 'alias_symbol']); HG = HG[HG.status == 'Approved']
hg = HG.dropna(subset=['ensembl_gene_id']).drop_duplicates('ensembl_gene_id').set_index('ensembl_gene_id').symbol
def table(df, key, col):   # 旧記号・別名 → 現行記号（1 つの遺伝子だけに対応するものに限る）
    t = {}
    for sym, v in zip(df[key], df[col].fillna('')):
        for a in [x.strip() for x in v.split('|') if x.strip()]: t.setdefault(a, set()).add(sym)
    return {a: next(iter(v)) for a, v in t.items() if len(v) == 1}
H_cur = set(HG.symbol); H_prev = table(HG, 'symbol', 'prev_symbol'); H_alias = table(HG, 'symbol', 'alias_symbol')
MG = pd.read_csv('meta/gene_sets/modules/MRK_List2.rpt', sep='\t', dtype=str, usecols=['Marker Symbol', 'Status', 'Marker Name', 'Marker Synonyms (pipe-separated)']); MG.columns = ['symbol', 'status', 'name', 'syn']
M_gen = set(tx.symbol); M_syn = table(MG[(MG.status == 'O') & MG.symbol.isin(M_gen)], 'symbol', 'syn'); M_wd = {s: n.split('=')[1].strip() for s, n in zip(MG.symbol, MG.name.fillna('')) if n.startswith('withdrawn, =') and ',' not in n.split('=')[1]}
FIX = []
def fix_human(s, set_name):
    if s in H_cur: return s
    for how, t in (('HGNC prev_symbol', H_prev), ('HGNC alias_symbol', H_alias)):
        if s in t: FIX.append(dict(gene_set=set_name, species='human', listed=s, current=t[s], how=how)); return t[s]
    FIX.append(dict(gene_set=set_name, species='human', listed=s, current='', how='対応なし（HGNC の承認記号・旧記号・別名にない、または複数に対応）')); return None
def fix_mouse(s, set_name):
    if s in M_gen: return s
    for how, t in (('MGI withdrawn', M_wd), ('MGI synonym', M_syn)):
        if s in t and t[s] in M_gen: FIX.append(dict(gene_set=set_name, species='mouse', listed=s, current=t[s], how=how)); return t[s]
    FIX.append(dict(gene_set=set_name, species='mouse', listed=s, current='', how='対応なし（GENCODE M39 の記号になく、MGI でも 1 つに決まらない）')); return None
tx['human_symbol'] = tx.human_ens.map(hg); tx.to_csv('analysis/genes/universe.tsv', sep='\t', index=False)
U = tx[tx.universe]; print('データセットごとに通った数:'); print(pd.Series({ds: len(P[ds]) for ds in alld}).to_string()); print('アレイで測られている遺伝子（GENCODE M39 にあるもの）:', int(tx.array.sum()))
print('主の RNA-seq 7 件の共通部分:', int(tx.rnaseq_all.sum()), '／ アレイも含めた共通部分（解析に使う集合）:', len(U), '／ うち 1 対 1 のオルソログあり:', int(U.human_ens.notna().sum()))
print('1 件だけ外したときの RNA-seq の共通部分:'); print(pd.Series({ds: int(tx[[d for d in dss if d != ds]].all(axis=1).sum()) for ds in dss}).to_string())
# ---- 遺伝子集合
sets = {}
iq = pd.read_csv('prereg/gene_sets/ISRmt_candidates.tsv', sep='\t'); sets['Quirós 2017 の 59（ミトコンドリアストレス共通応答。ヒトの記号）'] = ('human', set(iq[iq.in_quiros2017_tableS5_rnaseq_up == 1].gene_symbol_human)); sets['Reactome R-HSA-380994 の 27（感度分析。ヒトの記号）'] = ('human', set(iq[iq['in_reactome_R-HSA-380994'] == 1].gene_symbol_human))
ln = pd.read_csv('prereg/positive_control/lin2024_dele1_dependent.tsv', sep='\t')
for c, n in (('in_gastrocnemius_98', 'Lin 2024 腓腹筋 98'), ('in_tibialis_anterior_92', 'Lin 2024 前脛骨筋 92'), ('in_shared_69', 'Lin 2024 共通 69')): sets[n] = ('mouse_ens', set(ln[ln[c] == 1].ensembl_gene_id))
mp = pd.ExcelFile('meta/gene_sets/modules/Mouse.MitoCarta3.0.xls').parse('C MitoPathways').set_index('MitoPathway').Genes; g = lambda k: set(x.strip() for x in mp[k].split(','))
sets['OXPHOS（MitoCarta3.0 MitoPathways「OXPHOS」）'] = ('mouse', g('OXPHOS')); sets['ミトコンドリア翻訳（MitoPathways「Mitochondrial ribosome」＋「Translation」）'] = ('mouse', g('Mitochondrial ribosome') | g('Translation')); sets['一炭素代謝（MitoPathways「Folate and 1-C metabolism」）'] = ('mouse', g('Folate and 1-C metabolism'))
for l in open('meta/gene_sets/modules/ReactomePathways.gmt'):
    f = l.rstrip('\n').split('\t')
    if f[1] == 'R-HSA-71291': sets['アミノ酸代謝（Reactome R-HSA-71291、第 98 版。ヒトの記号）'] = ('human', set(f[2:]))
hm = {l.split('\t')[0]: set(l.rstrip('\n').split('\t')[2:]) for l in open('meta/gene_sets/modules/mh.all.v2026.1.Mm.symbols.gmt')}
for k, n in (('HALLMARK_UNFOLDED_PROTEIN_RESPONSE', 'タンパク質恒常性'), ('HALLMARK_INFLAMMATORY_RESPONSE', '炎症'), ('HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION', '線維化'), ('HALLMARK_MYOGENESIS', '筋再生')): sets[f'{n}（MSigDB Hallmark {k[9:]}、2026.1.Mm）'] = ('mouse', hm[k])
rows = []; mods = []
for name, (kind, genes) in sets.items():
    col = {'human': 'human_symbol', 'mouse': 'symbol', 'mouse_ens': 'ens'}[kind]
    fixed = genes if kind == 'mouse_ens' else {x for x in ((fix_human if kind == 'human' else fix_mouse)(g_, name) for g_ in sorted(genes)) if x}
    m = tx[tx[col].isin(fixed)].drop_duplicates(col)
    r = dict(gene_set=name, n_listed=len(genes), n_symbol_ok=len(fixed), n_mapped=len(m), n_in_universe=int(m.universe.sum()), n_in_universe_with_PRJEB73353=int(m.universe_with_PRJEB73353.sum()), n_rnaseq_all=int(m.rnaseq_all.sum()), n_on_array=int(m.array.sum()))
    for ds in alld: r['pass_' + ds] = int(m[ds].sum())
    rows.append(r); mods += [dict(gene_set=name, gene_id=a, symbol=b, in_universe=c) for a, b, c in zip(m.gene_id, m.symbol, m.universe)]
pd.DataFrame(FIX).to_csv('analysis/genes/symbol_fixes.tsv', sep='\t', index=False)
R = pd.DataFrame(rows); R.to_csv('analysis/genes/gene_set_retention.tsv', sep='\t', index=False); pd.DataFrame(mods).to_csv('analysis/genes/modules.tsv', sep='\t', index=False)
pd.set_option('display.width', 250, 'display.max_columns', 30, 'display.max_colwidth', 60); print(R.to_string(index=False))
q = R.iloc[0]; print('\n停止の条件（第 1.1 版）: 共通部分 < 8,000 →', len(U) < 8000, '／ Quirós のうちマウスに対応する遺伝子の半分以上が落ちる →', (q.n_mapped - q.n_in_universe) >= q.n_mapped / 2, f'（残り {q.n_in_universe}／{q.n_mapped}。一覧は {q.n_listed}）')
F = pd.DataFrame(FIX); print('\n記号を直した数:', int((F.current != '').sum()), '／ 対応なし:', int((F.current == '').sum())); print(F.groupby(['gene_set', 'how']).size().to_string())
