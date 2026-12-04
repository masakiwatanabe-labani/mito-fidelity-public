"""1 成分の設計（第 2.0 版の案）の部品。式は sim/one_sim.py の coef1 と同じ。誤差分散と区間は analysis/lib_components.py のものをそのまま使う。"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, 'analysis'); import lib_components as L
def coef1(b, v, ch, vc):
    w = (1 / v)[:, None]; a11 = (w * ch * ch).sum(0); m11 = a11 - (w * vc).sum(0); m11 = np.where(m11 <= 1e-9 * a11, np.nan, m11); pc = (w * ch * b).sum(0) / m11
    r = b[:, 0] - pc[0] * ch[:, 0]; p = w[:, 0] * (ch[:, 0] * r + vc[:, 0] * pc[0]); se = float(np.sqrt((p * p).sum()) / m11[0]) if np.isfinite(m11[0]) else np.nan
    spec = ((w[:, 0] * r * r).sum() - len(r)) / ((w[:, 0] * b[:, 0] ** 2).sum() - len(r)); return pc, se, float(spec), float(m11[0] / a11[0])
def apply(C, tags, U, ch, vc):
    """tags のデータセット（U のうち測られている遺伝子）に ĉ を当て、係数の平均と合わせた区間を返す。ch・vc は U の順。"""
    pcs, ses, per = [], [], {}
    for t in tags:
        d = C[t]; g = U.intersection(d.genes); i = U.get_indexer(g); j = d.genes.get_indexer(g); pc, se, sp, rel = coef1(d.boot()[j].astype(float), d.fit['var'].values[j], ch[i], vc[i]); pcs.append(pc); ses.append(se); per[t] = dict(pi=float(pc[0]), se=se, specific_frac=sp, n_genes=len(g), denom_ratio=rel)
        lo, hi, *_ = L.interval(pc[0], pc[1:], se); per[t].update(lower=lo, upper=hi, boot_fail=float(1 - np.isfinite(pc[1:]).mean()))
    pc = sum(pcs) / len(pcs); se = np.sqrt(sum(s * s for s in ses)) / len(ses); lo, hi, blo, bhi, fail = L.interval(pc[0], pc[1:], se)
    return dict(pi=float(pc[0]), lower=lo, upper=hi, se=se, boot_lo=blo, boot_hi=bhi, boot_fail=fail, per_dataset=per)
class One:
    def __init__(self, groups, U, C, weighted=False):
        self.gn = list(groups); self.groups = groups; self.U = U; self.C = C; self.w = weighted; self.GB = [self.gmean(groups[k]) for k in self.gn]
    def b(self, t): d = self.C[t]; return d.boot()[d.genes.get_indexer(self.U)].astype(np.float64)
    def v(self, t): d = self.C[t]; return d.fit['var'].values[d.genes.get_indexer(self.U)]
    def gmean(self, tags):
        if not self.w or len(tags) == 1: return sum(self.b(t) for t in tags) / len(tags)
        w = [1 / self.v(t) for t in tags]; return sum(wi[:, None] * self.b(t) for wi, t in zip(w, tags)) / sum(w)[:, None]
    def full(self): return L.mean_var(self.GB)
    def loo(self):
        K = len(self.gn); res = {}
        for k, name in enumerate(self.gn):
            ch, vc = L.mean_var([self.GB[j] for j in range(K) if j != k]); res[name] = apply(self.C, self.groups[name], self.U, ch, vc)
        return res
