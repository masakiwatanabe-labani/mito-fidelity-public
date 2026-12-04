"""Phase 3 の推定の部品。推定の式は事前登録 5.2〜5.4 節、コードは sim/loo_sim.py の coef・mean_var（vc_mode: scaled）と同じもの。"""
import os, zlib, numpy as np, pandas as pd
EFF = 'analysis/effects'; NB = 1000; SEED = 20261240
class DS:
    """1 つの対比。fit（効果、分散）、試料ごとの E・重み・計画行列、取り直しの層。boot(): 効果（遺伝子 × (1 + NB)。0 列目が元データ）。"""
    def __init__(self, tag):
        self.tag = tag; d = f'{EFF}/{tag}'; f = pd.read_csv(f'{d}/fit.tsv', sep='\t').set_index('ens'); self.fit = f; self.genes = f.index
    def boot(self):
        d = f'{EFF}/{self.tag}'; p = f'{d}/boot.npy'
        if os.path.exists(p): return np.load(p)
        E = pd.read_csv(f'{d}/E.tsv.gz', sep='\t', index_col=0); W = pd.read_csv(f'{d}/W.tsv.gz', sep='\t', index_col=0); assert (E.index == self.genes).all()
        con = np.array([float(x) for x in open(f'{d}/X.tsv').readline().split(':')[1].split(',')]); X = pd.read_csv(f'{d}/X.tsv', sep='\t', comment='#'); strata = X.strata.values; Xm = X.drop(columns=['sample', 'strata']).values.astype(float)
        E, W = E.values, W.values; rng = np.random.default_rng([SEED, zlib.crc32(self.tag.encode())]); out = np.empty((len(E), 1 + NB), np.float32); cells = [np.where(strata == s)[0] for s in pd.unique(strata)]
        for b in range(1 + NB):
            idx = np.arange(len(strata))
            if b:   # 層（群 × 共変量）ごとに個体を取り直す。計画行列は変わらず、発現値と精度の重みが試料ごと入れ替わる
                for c in cells: idx[c] = rng.choice(c, len(c))
            w = W[:, idx]; y = E[:, idx]; A = np.einsum('gn,np,nq->gpq', w, Xm, Xm); r = np.einsum('gn,np->gp', w * y, Xm)
            try: beta = np.linalg.solve(A, r[:, :, None])[:, :, 0]
            except np.linalg.LinAlgError: beta = np.stack([np.linalg.lstsq(A[i], r[i], rcond=None)[0] for i in range(len(A))])
            out[:, b] = beta @ con
        assert np.allclose(out[:, 0], self.fit.effect.values, atol=2e-3), (self.tag, np.abs(out[:, 0] - self.fit.effect.values).max())
        np.save(p, out); return out

def coef(b, v, ch, nh, vc, vn, se=False):
    """対象データの効果 b（G × B）を (ĉ, n̂) に回帰。X'WX から誤差分散の和を引く。sim/loo_sim.py の coef と同じ。"""
    w = (1 / v)[:, None]; wc, wn = w * ch, w * nh
    a11, a12, a22 = (wc * ch).sum(0), (wc * nh).sum(0), (wn * nh).sum(0); m11, m22 = a11 - (w * vc).sum(0), a22 - (w * vn).sum(0)
    det = m11 * m22 - a12 ** 2; bad = (det <= 1e-9 * a11 * a22) | (m11 <= 0) | (m22 <= 0); det = np.where(bad, np.nan, det)
    c1, c2 = (wc * b).sum(0), (wn * b).sum(0); pc, pn = (m22 * c1 - a12 * c2) / det, (m11 * c2 - a12 * c1) / det
    if not se: return pc, pn
    r = b[:, 0] - pc[0] * ch[:, 0] - pn[0] * nh[:, 0]; w0 = w[:, 0]
    p1 = w0 * (ch[:, 0] * r + vc[:, 0] * pc[0]); p2 = w0 * (nh[:, 0] * r + vn[:, 0] * pn[0])
    s11, s12, s22 = (p1 * p1).sum(), (p1 * p2).sum(), (p2 * p2).sum(); d = det[0]; i11, i12, i22 = m22[0] / d, -a12[0] / d, m11[0] / d
    vcc = i11 * i11 * s11 + 2 * i11 * i12 * s12 + i12 * i12 * s22; vnn = i12 * i12 * s11 + 2 * i12 * i22 * s12 + i22 * i22 * s22
    spec = ((w0 * r * r).sum() - len(r)) / ((w0 * b[:, 0] ** 2).sum() - len(r))   # モデル固有の変動の割合（17 節の V7）
    return pc, pn, np.sqrt(max(vcc, 0)), np.sqrt(max(vnn, 0)), spec

def mean_var(arrs):
    """K 個（G × B）の平均と誤差分散。各グループの効果を平均に合わせる傾きを掛けた残差から作る（5.2 節の手順 3）。K = 1 なら分散 0。"""
    K = len(arrs); m = sum(arrs) / K
    if K == 1: return m, np.zeros_like(m)
    mm = (m * m).sum(0); ss = sum((a - ((a * m).sum(0) / mm) * m) ** 2 for a in arrs) / (K - 1)
    return m, ss / K

def interval(pt, bs, se):
    """合わせた区間（5.4 節）。失敗した取り直しは下限では −∞、上限では +∞。パーセンタイルは外側に丸める。"""
    ok = np.isfinite(bs); lo = np.percentile(np.where(ok, bs, -np.inf), 2.5, method='lower'); hi = np.percentile(np.where(ok, bs, np.inf), 97.5, method='higher')
    if not np.isfinite(pt): return -np.inf, np.inf, lo, hi, 1 - ok.mean()
    with np.errstate(invalid='ignore'): L = pt - np.sqrt((pt - lo) ** 2 + (1.96 * se) ** 2); U = pt + np.sqrt((hi - pt) ** 2 + (1.96 * se) ** 2)
    return (L if np.isfinite(L) else -np.inf), (U if np.isfinite(U) else np.inf), lo, hi, 1 - ok.mean()

class Model:
    """groups: {グループ名: [tag...]}、nonp: [tag...]。universe: 使う遺伝子（ens の Index）。weighted: グループ内を精度で重みづけた平均にする（感度分析 3）。"""
    def __init__(self, groups, nonp, universe, cache, weighted=False):
        self.gn = list(groups); self.groups = groups; self.nonp = nonp; self.U = universe; self.weighted = weighted; self.c = cache
        for t in [t for g in groups.values() for t in g] + nonp: assert universe.isin(cache[t].genes).all(), t
        self.GB = [self.gmean(groups[k]) for k in self.gn]; self.NB = [self.b(t) for t in nonp]
    def b(self, t): d = self.c[t]; return d.boot()[d.genes.get_indexer(self.U)].astype(np.float64)
    def v(self, t): d = self.c[t]; return d.fit['var'].values[d.genes.get_indexer(self.U)]
    def gmean(self, tags):
        if not self.weighted or len(tags) == 1: return sum(self.b(t) for t in tags) / len(tags)
        w = [1 / self.v(t) for t in tags]; return sum(wi[:, None] * self.b(t) for wi, t in zip(w, tags)) / sum(w)[:, None]
    def apply(self, tags, ch, vc, nh, vn):
        """tags のデータセットに当て、係数の平均と区間を返す。"""
        pcs, pns, s1, s2, sp = [], [], [], [], []
        for t in tags: pc, pn, a, b_, s = coef(self.b(t), self.v(t), ch, nh, vc, vn, se=True); pcs.append(pc); pns.append(pn); s1.append(a); s2.append(b_); sp.append(s)
        pc = sum(pcs) / len(tags); pn = sum(pns) / len(tags); se_c = np.sqrt(sum(x * x for x in s1)) / len(tags); se_n = np.sqrt(sum(x * x for x in s2)) / len(tags)
        L, U, blo, bhi, fail = interval(pc[0], pc[1:], se_c)
        return dict(pi_c=pc[0], lo=L, hi=U, se=se_c, boot_lo=blo, boot_hi=bhi, boot_fail=fail, pi_n=pn[0], pi_n_lo=pn[0] - 1.96 * se_n, pi_n_hi=pn[0] + 1.96 * se_n, specific_frac=float(np.mean(sp)), per_dataset={t: (float(p[0]), float(q[0]), float(a), float(s)) for t, p, q, a, s in zip(tags, pcs, pns, s1, sp)})
    def full(self):
        ch, vc = mean_var(self.GB); nh, vn = mean_var(self.NB); return ch, vc, nh, vn
    def loadings(self, ch, nh, vn):
        """c̃ = ĉ − γ̂·n̂（重みなし。5.2 節の手順 6）。"""
        g = (ch[:, 0] * nh[:, 0]).sum() / ((nh[:, 0] ** 2).sum() - vn[:, 0].sum()); return ch[:, 0] - g * nh[:, 0], g
    def loo(self):
        K = len(self.gn); nh, vn = mean_var(self.NB); res = {}
        for k, name in enumerate(self.gn):
            ch, vc = mean_var([self.GB[j] for j in range(K) if j != k]); res[name] = self.apply(self.groups[name], ch, vc, nh, vn)
        return res
    def loo_nonp(self):
        ch, vc = mean_var(self.GB); res = {}
        for j, t in enumerate(self.nonp):
            nh, vn = mean_var([self.NB[i] for i in range(len(self.nonp)) if i != j]); res[t] = self.apply([t], ch, vc, nh, vn)
        return res
