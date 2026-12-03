#!/usr/bin/env python3
"""残差 SD（log2 スケール、遺伝子ごと、健常・対照群の中）の分布を、決めた借り先から推定して sim/noise_estimated.yaml に書く。
借り先のデータは分散の推定だけに使う。群間の比較はしない。
使い方: env/venv/bin/python sim/estimate_variance.py"""
import gzip, csv, io, sys, numpy as np, yaml, zipfile, re
V = 'sim/variance_sources/'
out = {}
def summarize(name, X, note, expressed):
    """X: 遺伝子 × サンプルの log2 値（対照のみ）。expressed: 使う遺伝子のマスク。"""
    sd = X[expressed].std(axis=1, ddof=1); sd = sd[sd > 0]; l = np.log(sd)
    out[name] = dict(meanlog=round(float(l.mean()), 3), sdlog=round(float(l.std()), 3), median_sd=round(float(np.median(sd)), 3), q10=round(float(np.quantile(sd, .1)), 3), q90=round(float(np.quantile(sd, .9)), 3),
                     n_samples=int(X.shape[1]), n_genes=int(expressed.sum()), source=note)
    print(name, out[name])
def cpm_log(C): return np.log2(C / C.sum(0, keepdims=True) * 1e6 + 1)

# --- マウス RNA-seq 1: GSE273310 腓腹筋の対照 6（Lin 2024 Dataset EV7 の length-scaled counts）
z = zipfile.ZipFile('meta/lin2024_suppl/44318_2024_242_MOESM9_ESM.xlsx')
sys.path.insert(0, 'scripts')
import subprocess
subprocess.run([sys.executable, 'scripts/xlsx_sheet_to_tsv.py', 'meta/lin2024_suppl/44318_2024_242_MOESM9_ESM.xlsx', 'length_scaled_epxression_counts', V + 'EV7_gastro_length_scaled_counts.tsv'], check=True)
rows = list(csv.reader(open(V + 'EV7_gastro_length_scaled_counts.tsv'), delimiter='\t')); h = rows[0]
ci = [i for i, c in enumerate(h) if c.startswith('G_Control_')]
C = np.array([[float(r[i] or 0) for i in ci] for r in rows[1:]]); L = cpm_log(C)
summarize('mouse_rnaseq_GSE273310_ctrl', L, 'GSE273310 腓腹筋 対照 6（Dataset EV7）、CPM>=1 の遺伝子', (C / C.sum(0) * 1e6).mean(1) >= 1)
# --- マウス RNA-seq 2: GSE156267 の count_table は 830 遺伝子しかなく（全遺伝子の表ではない）、分散の推定には使えない。再処理後に差し替える
out['mouse_rnaseq_GSE156267_ctrl'] = dict(status='使えない', reason='GEO の count_table.txt.gz は 830 行（遺伝子の一部）だけ。FASTQ からの再処理後に推定する')
# --- マウス RNA-seq 3: GSE217928 の sham（前脛骨筋の全筋）4 = TA_05〜TA_08（GEO の description と対応）
import pandas as pd
df = pd.read_excel(gzip.open(V + 'GSE217928_counts_RPMs_RPKMs.xls.gz'), engine='xlrd', sheet_name='read.counts')
C = df[['TA_05', 'TA_06', 'TA_07', 'TA_08']].to_numpy(float); L = cpm_log(C)
summarize('mouse_rnaseq_GSE217928_sham', L, 'GSE217928 前脛骨筋 sham 4（read.counts の TA_05〜08）、CPM>=1', (C / C.sum(0) * 1e6).mean(1) >= 1)
# --- ヒト RNA-seq: GTEx v8 骨格筋（TPM）
with gzip.open(V + 'gtex_v8_muscle_skeletal_gene_tpm.gct.gz', 'rt') as fh:
    fh.readline(); fh.readline(); h = fh.readline().rstrip('\n').split('\t')
    T = np.array([np.array(l.rstrip('\n').split('\t')[3:], dtype=np.float32) for l in fh])
L = np.log2(T + 1)
summarize('human_rnaseq_GTEx_muscle', L, f'GTEx v8 Muscle - Skeletal {T.shape[1]} サンプル、TPM の平均>=1。剖検の筋で、年齢・性別・虚血時間のばらつきを含む', T.mean(1) >= 1)
# --- ヒト アレイ
def series_matrix(path):
    meta = {}; data = []; ids = None
    with gzip.open(path, 'rt', errors='replace') as fh:
        for l in fh:
            if l.startswith('!Sample_'):
                k, *v = l.rstrip('\n').split('\t'); meta.setdefault(k, []).append([x.strip('"') for x in v])
            elif l.startswith('"ID_REF"'): ids = [x.strip('"') for x in l.rstrip('\n').split('\t')[1:]]
            elif ids is not None and not l.startswith('!'):
                p = l.rstrip('\n').split('\t')
                try: data.append([float(x) if x not in ('', 'null', 'NA') else np.nan for x in p[1:]])
                except ValueError: pass
    return meta, np.array(data)
meta, X = series_matrix(V + 'GSE47881_series_matrix.txt.gz')
pre = np.array(['pre-training' in t for t in meta['!Sample_title'][0]])
X = X[:, pre]; X = X[~np.isnan(X).any(1)]; X = np.log2(X) if np.nanmax(X) > 100 else X
summarize('human_array_GPL570_GSE47881_pre', X, f'GSE47881（GPL570）運動前 {int(pre.sum())}、健常 18〜75 歳。平均が中央値以上のプローブ', X.mean(1) >= np.median(X.mean(1)))
meta, X = series_matrix(V + 'GSE9676-GPL96_series_matrix.txt.gz')
keep = np.array(['before antibody enrichment scan 1' in t for t in meta['!Sample_title'][0]])      # 1 人 1 アレイ（増感前の 1 回目のスキャン）
X = X[:, keep]; X = X[~np.isnan(X).any(1)]; X = np.log2(np.clip(X, 1, None))                        # GCRMA の値（対数でない）を log2 に
summarize('human_array_GPL96_GSE9676', X, f'GSE9676（GPL96）健常 {int(keep.sum())} 人（若年・高齢、男女）、増感前の 1 回目のスキャンのみ。平均が中央値以上のプローブ', X.mean(1) >= np.median(X.mean(1)))
yaml.safe_dump(out, open('sim/noise_estimated.yaml', 'w'), allow_unicode=True, sort_keys=False)
