"""Phase 4 の部品。推定の式は analysis/lib_components.py（coef、mean_var、interval、Model）と analysis/v2/lib_one.py（coef1）をそのまま使う。
ここにあるのは、対象データの読み込み（取り直しで計画行列も試料ごと動かす。年齢のような連続の共変量があるため）と、統合・判定の規則（事前登録 9 節）。"""
import os, sys, zlib, numpy as np, pandas as pd
sys.path.insert(0, 'analysis'); sys.path.insert(0, 'analysis/v2'); import lib_components as L; from lib_one import coef1
class TDS:
    """対象データの 1 つの対比（analysis/p4/<mode>/effects/<tag>/）。L.DS と同じ使い方。"""
    def __init__(self, d, tag): self.dir = f'{d}/{tag}'; self.tag = tag; self.fit = pd.read_csv(f'{self.dir}/fit.tsv', sep='\t').set_index('ens'); self.genes = self.fit.index
    def boot(self):
        p = f'{self.dir}/boot.npy'
        if os.path.exists(p): return np.load(p)
        E = pd.read_csv(f'{self.dir}/E.tsv.gz', sep='\t', index_col=0).values; W = pd.read_csv(f'{self.dir}/W.tsv.gz', sep='\t', index_col=0).values
        con = np.array([float(x) for x in open(f'{self.dir}/X.tsv').readline().split(':')[1].split(',')]); X = pd.read_csv(f'{self.dir}/X.tsv', sep='\t', comment='#'); strata = X.strata.values; Xm = X.drop(columns=['sample', 'strata']).values.astype(float)
        rng = np.random.default_rng([L.SEED, zlib.crc32(self.tag.encode())]); out = np.empty((len(E), 1 + L.NB), np.float32); cells = [np.where(strata == s)[0] for s in pd.unique(strata)]
        for b in range(1 + L.NB):
            idx = np.arange(len(strata))
            if b:
                for c in cells: idx[c] = rng.choice(c, len(c))
            w = W[:, idx]; y = E[:, idx]; Xb = Xm[idx]; A = np.einsum('gn,np,nq->gpq', w, Xb, Xb); r = np.einsum('gn,np->gp', w * y, Xb)
            try: beta = np.linalg.solve(A, r[:, :, None])[:, :, 0]
            except np.linalg.LinAlgError: beta = np.einsum('gpq,gq->gp', np.linalg.pinv(A), r)   # 取り直しで計画行列が退化したとき（共変量が推定できない）は最小ノルム解
            out[:, b] = beta @ con
        assert np.allclose(out[:, 0], self.fit.effect.values, atol=2e-3), (self.tag, np.abs(out[:, 0] - self.fit.effect.values).max())
        np.save(p, out); return out
def fit_target(d, U, ch, vc, nh, vn):
    """対象データ d を、U のうち測られている遺伝子で (ĉ, n̂) に当てる（2 成分）と、ĉ だけに当てる（1 成分）。"""
    g = U.intersection(d.genes); i = U.get_indexer(g); j = d.genes.get_indexer(g); b = d.boot()[j].astype(float); v = d.fit['var'].values[j]
    pc, pn, s1, s2, sp = L.coef(b, v, ch[i], nh[i], vc[i], vn[i], se=True); p1, e1, sp1, _ = coef1(b, v, ch[i], vc[i])
    return dict(tag=d.tag, n_genes=len(g), pc=pc, pn=pn, se_c=s1, se_n=s2, spec=float(sp), p1=p1, se1=e1, spec1=sp1)
def pooled(fits, which='pc'):
    """統合推定値（係数の平均）と区間。which: pc（共通成分、合わせた区間）、pn（非特異的傷害成分、解析的な区間）、p1（1 成分、合わせた区間）。"""
    k = len(fits); arr = sum(f[which] for f in fits) / k; se = np.sqrt(sum(f[{'pc': 'se_c', 'pn': 'se_n', 'p1': 'se1'}[which]] ** 2 for f in fits)) / k
    if which == 'pn': return dict(est=float(arr[0]), lower=float(arr[0] - 1.96 * se), upper=float(arr[0] + 1.96 * se), se=float(se), boot_fail=float(1 - np.isfinite(arr[1:]).mean()))
    lo, hi, blo, bhi, fail = L.interval(arr[0], arr[1:], se); return dict(est=float(arr[0]), lower=float(lo), upper=float(hi), se=float(se), boot_lo=float(blo), boot_hi=float(bhi), boot_fail=float(fail))
def read_rule(r, side=None):
    """予測 2 と 3 の読み方（9 節）。side: GSE18715 を除いた統合の点推定（予測 2 の付帯条件）。"""
    pos = r['lower'] > 0; small = r['upper'] < 0.3
    if pos and side is not None and not side > 0: return '判定できない（下限 > 0 だが、GSE18715 を除いた統合の点推定が正でない）'
    if pos and small: return '支持。ただし効果は小さい（0.3 未満）'
    if pos: return '支持'
    if small: return '意味のある大きさの効果はない'
    return '判定できない'
def fmt(r): return f"{r['est']:.3f} [{r['lower']:.3f}, {r['upper']:.3f}]" if np.isfinite(r['est']) else '計算できない'
