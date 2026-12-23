"""V2.2.2 研究數據分析（依 PLAN.md）。讀 raw/*.json，輸出各實驗資料夾：
raw_data.csv、summary.csv、comparison.csv、charts/*.png、experiment_notes.md，以及 results.json（報告引用的數字）。
比較分成三個層級：「主要」與「次要」是開跑前在 PLAN.md 寫定的；「補充」是計畫之後才加入的，只用來解釋，不當主要結論。
用法：先 node run.js exp1 exp2 exp4 exp5 exp6，再 node geneflow.js 有屏障、node geneflow.js 無屏障，最後 python3 analyze.py"""
import json, math, os
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(BASE, 'raw')
INK, INK2, GRID = '#191919', '#5c5c5c', '#e8e8e8'
plt.rcParams.update({'font.family': ['Noto Sans CJK TC', 'sans-serif'], 'axes.unicode_minus': True, 'font.size': 12,
                     'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#9a9a9a', 'axes.linewidth': .8,
                     'axes.labelcolor': INK, 'text.color': INK, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.grid': True, 'axes.grid.axis': 'y', 'grid.color': GRID, 'grid.linewidth': .8, 'axes.axisbelow': True,
                     'lines.solid_capstyle': 'round', 'lines.solid_joinstyle': 'round', 'legend.frameon': False, 'legend.fontsize': 11,
                     'figure.dpi': 150, 'savefig.dpi': 180, 'figure.facecolor': 'white'})
RNG_SEED = 20261223
GREY, BLUE, ORANGE, AQUA = '#8c8c8c', '#257de0', '#f47230', '#00b894'   # 對照組用灰色；其餘三色已用色盲檢查程式驗證
COL = {'無指定選汰': GREY, '方向性': ORANGE, '穩定性': BLUE, '分裂性': AQUA, '有天敵': BLUE, '無天敵': GREY,
       '小族群': ORANGE, '大族群': BLUE, '有屏障': BLUE, '無屏障': GREY, '突變率 4%': BLUE, '突變率 0': GREY}

# ---------- 欄位名稱（raw_data.csv 用中文欄名） ----------
COLS = [('t', '代'), ('gen', '模型內部世代'), ('wallDuring', '本代有屏障（1＝有）'), ('n', '族群數量'), ('nL', '左區數量'), ('nR', '右區數量'),
        ('c', '平均體色'), ('cL', '左區平均體色'), ('cR', '右區平均體色'), ('sdc', '體色表現型標準差'),
        ('pL', '淺色比例（<33.3）'), ('pM', '中間型比例'), ('pD', '深色比例（>66.7）'), ('ends', '兩端比例（淺＋深）'),
        ('e0', '體色=0比例'), ('e1', '體色=100比例'), ('bc', '雙峰係數BC'), ('vr', '谷底比'), ('bim', '雙峰判斷'),
        ('Q', '左右區域體色差異η²'), ('gap', '左右平均體色差距'), ('localAdapt', '兩區與各自背景的平均差距'),
        ('mm', '個體平均保護色差異'), ('D', '平均體色與背景的差距D'), ('bgL', '左區背景'), ('bgR', '右區背景'),
        ('v', '平均速度'), ('z', '平均體型'), ('r', '平均抗病力'), ('o', '平均鮮豔度'), ('k', '平均擇偶挑剔度'),
        ('gA', '體色等位基因效應值標準差'), ('gW', '體色個體內兩份等位基因效應值差'),
        ('np', '天敵數量'), ('ps', '天敵平均視力'), ('psp', '天敵平均速度'),
        ('pred', '本代被吃'), ('starve', '本代餓死'), ('heat', '本代溫度不適死亡'), ('sick', '本代疾病死亡'), ('sel', '本代被指定選汰淘汰'),
        ('deaths', '本代死亡合計'), ('survivors', '本代活到繁殖'), ('nomate', '本代找不到配偶次數'),
        ('nEv', '本代交配配對數'), ('cross', '本代跨區交配數'), ('crossProp', '本代跨區交配比例'),
        ('RI', '本代跨區交配減少指數'), ('rin', '跨區交配減少指數NA代碼'), ('RIs', '本代扣除距離後的跨區交配減少'), ('risn', '扣除距離NA代碼'),
        ('mig', '本代遷徙次數'), ('mutA', '本代新突變數（全部等位基因）'), ('mutC', '本代新突變數（體色基因座）'), ('mutKids', '本代經過突變的子代數'),
        ('moved', '本代越過中線後活到繁殖的個體數'), ('mo2', '本代子代中母親出生在另一側的隻數'), ('fa2', '本代子代中父親出生在另一側的隻數'), ('m', '跨區基因流比例m'),
        ('pborn', '本代天敵新生'), ('pdied', '本代天敵死亡')]
NAME = dict(COLS)


def load(exp):
    with open(os.path.join(RAW, exp + '.json'), encoding='utf8') as f:
        J = json.load(f)
    recs, dists, meta = [], [], []
    for g in J['groups']:
        for run in g['runs']:
            meta.append({'組別': g['name'], '種子': run['seed'], '滅絕於第幾代': run['extinctAt'], '記錄到第幾代': run['rows'][-1]['t']})
            for r in run['rows']:
                d = {'group': g['name'], 'seed': run['seed']}
                d.update({k: r.get(k) for k, _ in COLS if k in r})
                recs.append(d)
            for t, v in run['dist'].items():
                dists.append({'group': g['name'], 'seed': run['seed'], 't': int(t), **v})
    df = pd.DataFrame(recs)
    for k in df.columns:
        if k not in ('group',):
            df[k] = pd.to_numeric(df[k], errors='coerce')
    df['ends'] = df['pL'] + df['pD']
    df['gap'] = (df['cL'] - df['cR']).abs()
    df['localAdapt'] = ((df['cL'] - df['bgL']).abs() + (df['cR'] - df['bgR']).abs()) / 2
    df['D'] = (df['c'] - df['bgL']).abs()
    df['deaths'] = df[['pred', 'starve', 'heat', 'sick', 'sel']].sum(axis=1, min_count=1)
    df['survivors'] = df['n'] - df['deaths']
    df['crossProp'] = np.where(df['nEv'] > 0, df['cross'] / df['nEv'].where(df['nEv'] > 0), np.nan)
    return J, df, pd.DataFrame(dists), pd.DataFrame(meta)


# ---------- 統計 ----------
def describe(x):
    x = np.asarray(x, float); x = x[~np.isnan(x)]; n = len(x)
    if n == 0:
        return dict(n=0, mean=np.nan, sd=np.nan, lo=np.nan, hi=np.nan, median=np.nan, min=np.nan, max=np.nan)
    m = x.mean(); sd = x.std(ddof=1) if n > 1 else np.nan
    h = stats.t.ppf(.975, n - 1) * sd / math.sqrt(n) if n > 1 else np.nan
    return dict(n=n, mean=m, sd=sd, lo=m - h, hi=m + h, median=float(np.median(x)), min=x.min(), max=x.max())


def paired(a, b):
    """a、b：依種子對齊的陣列（NaN＝缺值）。回傳配對差的各項統計。"""
    a = np.asarray(a, float); b = np.asarray(b, float); ok = ~np.isnan(a) & ~np.isnan(b)
    d = a[ok] - b[ok]; n = len(d)
    R = dict(n=n, excluded=int(len(a) - n), meanA=a[ok].mean() if n else np.nan, meanB=b[ok].mean() if n else np.nan)
    if n < 3:
        return R
    m = d.mean(); sd = d.std(ddof=1); R.update(diff=m, sdd=sd)
    if sd > 0:
        se = sd / math.sqrt(n); tc = stats.t.ppf(.975, n - 1)
        R.update(lo=m - tc * se, hi=m + tc * se, t=m / se, df=n - 1, p_t=2 * stats.t.sf(abs(m / se), n - 1), dz=m / sd,
                 p_sw=stats.shapiro(d).pvalue)
    else:
        R.update(lo=m, hi=m, t=np.nan, df=n - 1, p_t=np.nan, dz=np.nan, p_sw=np.nan)
    nz = d[d != 0]
    if len(nz) > 0:
        w = stats.wilcoxon(d, zero_method='wilcox', alternative='two-sided', method='auto')
        ranks = stats.rankdata(np.abs(nz)); wp = ranks[nz > 0].sum(); wm = ranks[nz < 0].sum()
        R.update(W=w.statistic, p_w=w.pvalue, rrb=(wp - wm) / (wp + wm))
        R.update(npos=int((d > 0).sum()), nneg=int((d < 0).sum()), nzero=int((d == 0).sum()),
                 p_sign=stats.binomtest(int((d > 0).sum()), int((d != 0).sum()), .5).pvalue)
    rng = np.random.default_rng(RNG_SEED)
    meds = np.median(d[rng.integers(0, n, (10000, n))], axis=1)
    R.update(median=float(np.median(d)), med_lo=float(np.percentile(meds, 2.5)), med_hi=float(np.percentile(meds, 97.5)))
    use_w = (not np.isnan(R.get('p_sw', np.nan))) and R['p_sw'] < .05
    R['test'] = 'Wilcoxon（差值非常態）' if use_w else '配對 t'
    R['p'] = R.get('p_w') if use_w else R.get('p_t')
    return R


def onesample(x):
    x = np.asarray(x, float); x = x[~np.isnan(x)]; R = paired(x, np.zeros_like(x)); R['test'] = R['test'].replace('配對 t', '單一樣本 t'); return R


def holm(ps):
    ps = np.asarray(ps, float); order = np.argsort(ps); m = len(ps); adj = np.empty(m); run = 0
    for i, j in enumerate(order):
        run = max(run, (m - i) * ps[j]); adj[j] = min(1, run)
    return adj


def fmt_p(p):
    if p is None or (isinstance(p, float) and np.isnan(p)):
        return 'NA'
    return '< 0.0001' if p < 1e-4 else f'{p:.4f}'


def pp(p):
    """報告用的 p 值寫法。"""
    f = fmt_p(p)
    return 'p ' + f if f.startswith('<') else 'p＝' + (f'{p:.3f}' if p >= .001 else f)


def num(x, d=1, sign=False):
    return ((f'{x:+.{d}f}' if sign else f'{x:.{d}f}').replace('-', '−')) if x is not None and np.isfinite(x) else 'NA'


# 各指標在文字與圖裡的單位、倍率、小數位（CSV 一律保留原始單位）
FM = {'c': ('', 1, 1), 'sdc': ('', 1, 1), 'n': (' 隻', 1, 1), 'nL': (' 隻', 1, 1), 'nR': (' 隻', 1, 1), 'ends': (' 個百分點', 100, 1), 'pM': (' 個百分點', 100, 1),
      'ends01': (' 個百分點', 100, 1), 'dist50': ('', 1, 1), 'bc': ('', 1, 3), 'D': ('', 1, 1), 'mm': ('', 1, 1), 'gap': ('', 1, 1), 'Q': ('', 1, 3), 'localAdapt': ('', 1, 1),
      'crossProp': (' 個百分點', 100, 2), 'm': (' 個百分點', 100, 2), 'RIs': ('', 1, 3), 'gA': ('', 1, 2), 'gW': ('', 1, 2), 'ret': (' 個百分點', 100, 1), 'r': ('', 1, 3), 'dc': ('', 1, 1)}


def line(R, key, holm_p=None):
    u, k, d = FM[key]
    t = (f'差 {num(R["diff"]*k, d, True)}{u}（95% 信賴區間 {num(R["lo"]*k, d, True)} 到 {num(R["hi"]*k, d, True)}），{R["test"]}，{pp(R["p"])}'
         + (f'（Holm 校正後 {pp(holm_p)}）' if holm_p is not None else '') + f'，效果量 dz＝{num(R["dz"], 2, True)}；{R.get("npos", 0)} 個種子為正、{R.get("nneg", 0)} 個為負，配對 {R["n"]} 個')
    other = f'穩健性檢查：配對 t {pp(R["p_t"])}' if R['test'].startswith('Wilcoxon') else f'穩健性檢查：Wilcoxon {pp(R["p_w"])}'
    return t + f'。{other}、符號檢定 {pp(R["p_sign"])}'


class Exp:
    def __init__(self, exp, folder):
        self.J, self.df, self.dist, self.meta = load(exp)
        self.dir = os.path.join(BASE, folder); os.makedirs(os.path.join(self.dir, 'charts'), exist_ok=True)
        self.groups = [g['name'] for g in self.J['groups']]
        self.seeds = self.J['seeds']; self.comp = []; self.summ = []; self.charts = []

    def at(self, group, t, key):
        s = self.df[(self.df.group == group) & (self.df.t == t)].set_index('seed')[key]
        return s.reindex(self.seeds).to_numpy(float)

    def per_seed(self, group, key, t0, t1):
        s = self.df[(self.df.group == group) & (self.df.t >= t0) & (self.df.t <= t1)].groupby('seed')[key].mean()
        return s.reindex(self.seeds).to_numpy(float)

    def add_summary(self, keys, ts):
        for k in keys:
            for g in self.groups:
                for t in ts:
                    d = describe(self.at(g, t, k))
                    self.summ.append({'指標': NAME.get(k, k), '組別': g, '代': t, '種子數': d['n'], '平均': d['mean'], '標準差': d['sd'],
                                      '95%信賴區間下限': d['lo'], '95%信賴區間上限': d['hi'], '中位數': d['median'], '最小': d['min'], '最大': d['max']})

    def add_comp(self, label, metric, t, R, level):
        self.comp.append({'比較': label, '指標': metric, '代': t, '層級': level, '配對種子數': R.get('n'), '排除的種子數': R.get('excluded'),
                          '實驗組平均': R.get('meanA'), '對照組平均': R.get('meanB'), '差值平均': R.get('diff'), '差值標準差': R.get('sdd'),
                          '差值95%信賴區間下限': R.get('lo'), '差值95%信賴區間上限': R.get('hi'), 't': R.get('t'), '自由度': R.get('df'),
                          'p（配對t）': R.get('p_t'), '效果量dz': R.get('dz'), 'Wilcoxon W': R.get('W'), 'p（Wilcoxon）': R.get('p_w'),
                          '等級雙列相關': R.get('rrb'), '差值>0的種子數': R.get('npos'), '差值<0的種子數': R.get('nneg'), '差值=0的種子數': R.get('nzero'),
                          'p（符號檢定）': R.get('p_sign'), 'Shapiro–Wilk p': R.get('p_sw'), '中位數差': R.get('median'),
                          '中位數差bootstrap 95%下限': R.get('med_lo'), '中位數差bootstrap 95%上限': R.get('med_hi'),
                          '採用的檢定': R.get('test'), '採用的p': R.get('p'), 'Holm校正後p': None})
        return R

    def write(self, notes):
        cols = ['group', 'seed'] + [k for k, _ in COLS if k in self.df.columns]
        kw = dict(index=False, encoding='utf-8-sig', float_format='%.6g')
        self.df[cols].rename(columns={'group': '組別', 'seed': '種子', **NAME}).to_csv(os.path.join(self.dir, 'raw_data.csv'), **kw)
        pd.DataFrame(self.summ).to_csv(os.path.join(self.dir, 'summary.csv'), **kw)
        pd.DataFrame(self.comp).to_csv(os.path.join(self.dir, 'comparison.csv'), **kw)
        with open(os.path.join(self.dir, 'experiment_notes.md'), 'w', encoding='utf8') as f:
            f.write(notes)

    def csv(self, name, rows):
        pd.DataFrame(rows).to_csv(os.path.join(self.dir, name), index=False, encoding='utf-8-sig', float_format='%.6g')

    def agg(self, g, key, t0=0, t1=10**9):
        d = self.df[(self.df.group == g) & (self.df.t >= t0) & (self.df.t <= t1)].groupby('t')[key].agg(['mean', 'std', 'count'])
        d = d[d['count'] > 0]; d['h'] = stats.t.ppf(.975, np.maximum(d['count'] - 1, 1)) * d['std'] / np.sqrt(d['count']); return d

    def band(self, ax, key, groups=None, t0=0, t1=10**9, k=1, labels=None, dec=1, ends=True, colors=None, ls=None):
        """每組：各代種子平均（線）與 95% 信賴區間（帶狀），右端標出組名與最後一代的平均。"""
        items = []
        for g in (groups or self.groups):
            d = self.agg(g, key, t0, t1); c = (colors or COL).get(g, INK); lab = (labels or {}).get(g, g)
            ax.fill_between(d.index, (d['mean'] - d['h']) * k, (d['mean'] + d['h']) * k, color=c, alpha=.14, lw=0)
            ax.plot(d.index, d['mean'] * k, color=c, lw=2, ls=(ls or {}).get(g, '-'), label=lab)
            items.append((d.index[-1], d['mean'].iloc[-1] * k, f'{lab}：{num(d["mean"].iloc[-1]*k, dec)}', c))
        if ends:
            end_labels(ax, items)

    def save(self, fig, name, title, note, sub=None):
        """標題、副標題在上，註解在圖的下方（不壓到軸標題）。"""
        fig.canvas.draw(); h = fig.get_size_inches()[1]
        fig.text(.012, 1 + (.36 if sub else .08) / h, title, fontsize=15, fontweight='bold', va='bottom', ha='left')
        if sub:
            fig.text(.012, 1 + .06 / h, sub, fontsize=11.5, color=INK2, va='bottom', ha='left')
        fig.text(.012, -.08 / h, note, fontsize=9.5, color=INK2, va='top', ha='left', linespacing=1.5)
        fig.savefig(os.path.join(self.dir, 'charts', name), bbox_inches='tight', pad_inches=.18); plt.close(fig); self.charts.append(name)


XG = '世代（第 0 代＝起始族群）'
SEED_NOTE = '種子 501–530；模型 V2.2.2'
BAND_NOTE = f'線＝30 個種子的平均（n＝30）；帶狀範圍＝平均的 95% 信賴區間（t 分布）；{SEED_NOTE}'
PAIR_NOTE = f'每個點是一個種子（n＝30 對），灰線連接同一個種子；黑色菱形＝平均，誤差線＝平均的 95% 信賴區間；{SEED_NOTE}'


def new(w=8.6, h=4.8, r=1, c=1, **k):
    return plt.subplots(r, c, figsize=(w, h), layout='constrained', **k)


def end_labels(ax, items, gap=15, dx=10):
    """線的右端標上名稱與數值；太擠時上下錯開並畫細引線。"""
    ax.set_xlim(right=max(x for x, *_ in items)); fig = ax.figure; fig.canvas.draw(); pts = sorted((ax.transData.transform((x, y))[1], x, y, t, c) for x, y, t, c in items)
    ys = [p[0] for p in pts]; g = gap * fig.dpi / 72
    for _ in range(300):
        mv = False
        for i in range(len(ys) - 1):
            d = ys[i + 1] - ys[i]
            if d < g - .01:
                ys[i] -= (g - d) / 2; ys[i + 1] += (g - d) / 2; mv = True
        if not mv:
            break
    for (y0, x, y, t, c), y1 in zip(pts, ys):
        off = (y1 - y0) * 72 / fig.dpi
        ax.annotate(t, xy=(x, y), xytext=(dx if abs(off) < 2 else dx + 8, off), textcoords='offset points', va='center', ha='left', fontsize=11, color=INK, annotation_clip=False,
                    arrowprops=dict(arrowstyle='-', color='#a8a8a8', lw=.8, shrinkA=1, shrinkB=3) if abs(off) >= 2 else None)
        ax.plot([x], [y], 'o', ms=6.5, color=c, mec='white', mew=1.4, zorder=6, clip_on=False)


def ref(ax, y, text, x=.01, va='bottom', ha='left'):
    ax.axhline(y, color=INK2, lw=1.4, ls=(0, (6, 4)), zorder=1.5)
    ax.annotate(text, xy=(x, y), xycoords=('axes fraction', 'data'), xytext=(0, 3 if va == 'bottom' else -3), textcoords='offset points', va=va, ha=ha, fontsize=10.5, color=INK2)


def vline(ax, x, text):
    ax.axvline(x, color=INK2, lw=1.4, ls=(0, (6, 4)), zorder=1.5)
    ax.annotate(text, xy=(x, 1), xycoords=('data', 'axes fraction'), xytext=(-5, -4), textcoords='offset points', va='top', ha='right', fontsize=10.5, color=INK2)


def paired_panel(ax, a, b, gA, gB, ylabel, R, key, k=1):
    """左＝對照組，右＝實驗組。"""
    a, b = np.asarray(a) * k, np.asarray(b) * k
    for i in range(len(a)):
        if not (np.isnan(a[i]) or np.isnan(b[i])):
            ax.plot([0, 1], [b[i], a[i]], color='#cfcfcf', lw=.9, zorder=1)
    for x, v, g in ((0, b, gB), (1, a, gA)):
        ax.scatter(np.full(len(v), x), v, color=COL.get(g, INK), s=30, zorder=2, edgecolor='white', linewidth=.7)
        d = describe(v); xx = x + (.16 if x else -.16)
        ax.errorbar(xx, d['mean'], yerr=[[d['mean'] - d['lo']], [d['hi'] - d['mean']]], fmt='D', color=INK, ms=6, capsize=4, lw=1.5, zorder=3)
        ax.annotate(num(d['mean'], FM[key][2]), xy=(xx, d['mean']), xytext=(9 if x else -9, 0), textcoords='offset points', va='center', ha='left' if x else 'right', fontsize=11)
    ax.set_xticks([0, 1]); ax.set_xticklabels([f'{gB}\n（n＝{int((~np.isnan(b)).sum())}）', f'{gA}\n（n＝{int((~np.isnan(a)).sum())}）'], fontsize=12, color=INK)
    ax.set_xlim(-.55, 1.55); ax.set_ylabel(ylabel)


def stat_sub(R, key):
    u, k, d = FM[key]; u = u.strip()
    return f'平均差 {num(R["diff"]*k, d, True)}{(" " + u) if u else ""}（95% 信賴區間 {num(R["lo"]*k, d, True)} 到 {num(R["hi"]*k, d, True)}）\n{R["test"]} {pp(R["p"])}，dz＝{num(R["dz"], 2, True)}'


CBINS = [f'{5*i}–{5*i+5}' for i in range(20)]
ABINS = [f'{-30+2*i}–{-28+2*i}' for i in range(35)]


def color_props(E, group, t):
    d = E.dist[(E.dist.group == group) & (E.dist.t == t)]
    return np.array([np.array(c, float) / max(1, sum(c)) for c in d.color]), d.seed.to_numpy()


def allele_props(E, group, t):
    d = E.dist[(E.dist.group == group) & (E.dist.t == t)]
    return np.array([np.array(a['h'], float) / max(1, a['n']) for a in d.allele])


def write_dists(E, allele=False):
    E.csv('color_distribution.csv', [{'組別': r.group, '種子': r.seed, '代': r.t, '體色區間': CBINS[i], '個體數': c, '比例': c / max(1, sum(r.color))}
                                     for _, r in E.dist.iterrows() for i, c in enumerate(r.color)])
    if allele:
        rows = []
        for _, r in E.dist.iterrows():
            a = r.allele; b = {'組別': r.group, '種子': r.seed, '代': r.t}
            rows += [{**b, '效應值區間': ABINS[i], '等位基因數': c, '比例': c / a['n']} for i, c in enumerate(a['h'])]
            rows += [{**b, '效應值區間': '< −30', '等位基因數': a['lo'], '比例': a['lo'] / a['n']}, {**b, '效應值區間': '≥ 40', '等位基因數': a['hi'], '比例': a['hi'] / a['n']}]
        E.csv('allele_distribution.csv', rows)


def anomalies(E, keys):
    out = [f'- {m["組別"]} 種子 {m["種子"]}：第 {int(m["滅絕於第幾代"])} 代滅絕（之後的值缺失）' for _, m in E.meta.iterrows() if pd.notna(m['滅絕於第幾代'])]
    ext = len(out)
    for k in keys:
        for g in E.groups:
            na = int(E.df[E.df.group == g][k].isna().sum())
            if na:
                out.append(f'- {g}：「{NAME.get(k, k)}」有 {na} 個缺值（單位：種子 × 代）')
    return ext, out


PDESC = {'bgL': '左區背景深淺', 'bgR': '右區背景深淺', 'T': '溫度', 'warm': '每代升溫', 'rain': '降雨量 %', 'pol': '污染', 'hab': '棲地面積 %', 'K': '環境負載力', 'predOn': '天敵可演化',
         'pred': '起始天敵數', 'palt': '天敵的其他食物', 'ps0': '天敵起始視力', 'pv0': '天敵起始速度', 'pmut': '天敵突變幅度', 'dis': '疾病強度', 'wall': '屏障', 'mig': '有屏障時的遷徙率 %',
         'imm': '外地遷入（隻／代）', 'disp': '後代擴散距離 px', 'sexual': '有性生殖', 'mutR': '突變率 %', 'mutS': '突變幅度', 'sexSel': '性擇強度', 'n': '起始數量', 'c': '起始平均體色',
         'cv': '體色個體差異', 'v': '起始平均速度', 'z': '起始平均體型', 'tv': '速度與體型差異', 'f': '繁殖力', 'r0': '起始抗病力', 'o0': '起始鮮豔度', 'k0': '起始擇偶挑剔度',
         'selMode': '指定選汰模式（0 關、1 方向性、2 穩定性、3 分裂性）', 'selDir': '有利方向（1＝偏深）', 'selStr': '選汰強度 %', 'selOpt': '目標體色', 'seed': '種子'}


def params_table(E, over=None):
    G = [(g['name'], {**g['runs'][0]['P'], **g['cfg'], **(over or {}).get(g['name'], {})}) for g in E.J['groups']]
    keys = [k for k in G[0][1] if k != 'seed']; diff = [k for k in keys if len({str(P[k]) for _, P in G}) > 1]
    L = ['| 參數 | ' + ' | '.join(n for n, _ in G) + ' |', '|---|' + '---|' * len(G)]
    for k in diff + [k for k in keys if k not in diff]:
        b = '**' if k in diff else ''
        L.append(f'| {b}{PDESC.get(k, k)}（`{k}`）{b} | ' + ' | '.join(f'{b}{P[k]}{b}' for _, P in G) + ' |')
    return '\n'.join(L)


def notes(E, q, design, res, over=None, files='', extra=''):
    a = E.J; t = lambda s: pd.Timestamp(s).tz_convert('Asia/Taipei').strftime('%Y-%m-%d %H:%M')
    return (f'# {a["name"]}\n\n- 研究問題：{q}\n- 模型：`src/sim.js` V2.2.2（commit `ed50c87`），沒有修改；用只讀不寫的量測版 `harness.js` 記錄，已證明和原版結果相同。\n'
            f'- 種子：501–530，每組 30 個，各組用同樣的種子配對。\n- 代數：{a["G"]} 次繁殖。第 0 代＝起始族群（模型內部第 1 代），第 t 代＝第 t 次繁殖後的族群。\n'
            f'- 執行時間：{t(a["startedAt"])} 到 {t(a["finishedAt"])}（{a["seconds"]:.0f} 秒）。分析計畫在執行前已 commit（`PLAN.md`，`e384956`，19:15）。\n\n'
            f'## 設計\n\n{design}\n\n{res}\n\n## 檔案\n\n- `raw_data.csv`：每組 × 每個種子 × 每代的完整記錄。「本代…」的欄位是該代發生的事件，最後一代沒有事件，所以是空白。\n'
            '- `summary.csv`：各組在指定世代的平均、標準差、95% 信賴區間、中位數、最小、最大、種子數。\n'
            '- `comparison.csv`：配對比較：差值與信賴區間、配對 t、效果量 dz、Wilcoxon、符號檢定、Shapiro–Wilk、採用的檢定。「層級」欄標明主要、次要或補充。\n'
            f'- `color_distribution.csv`：指定世代每個種子的體色分布（每 5 一格）。\n{files}- `charts/`：' + '、'.join(f'`{c}`' for c in E.charts) + f'。\n{extra}'
            f'\n## 實際參數\n\n粗體是各組不同的參數，其他都相同。\n\n{params_table(E, over)}\n')


RES = {}


def keep(name, R=None, **k):
    """存進 results.json，讓報告引用的每個數字都查得到。"""
    v = {a: (None if isinstance(b, float) and not np.isfinite(b) else (float(b) if isinstance(b, (np.floating,)) else int(b) if isinstance(b, np.integer) else b)) for a, b in {**(R or {}), **k}.items()}
    RES[name] = v


# ================= 實驗一 =================
def exp1():
    E = Exp('exp1', 'exp1_三種天擇比較'); C = '無指定選汰'; M = ['方向性', '穩定性', '分裂性']; T = [0, 25, 50, 75, 100]; df = E.df
    df['ends01'] = df.e0 + df.e1; df['dist50'] = (df.c - 50).abs(); df['minEnd'] = df[['pL', 'pD']].min(axis=1)
    NAME.update({'ends01': '體色=0或100的比例', 'dist50': '|平均體色 − 50|', 'minEnd': '較少的那一端的比例'})
    E.add_summary(['c', 'sdc', 'n', 'pL', 'pM', 'pD', 'ends', 'e0', 'e1', 'ends01', 'bc', 'vr', 'dist50', 'minEnd'], T)
    prim = [('方向性', 'c'), ('穩定性', 'sdc'), ('分裂性', 'ends')]
    Rp = [E.add_comp(f'{g} − {C}', NAME[k], 100, paired(E.at(g, 100, k), E.at(C, 100, k)), '主要') for g, k in prim]
    hp = holm([R['p'] for R in Rp])
    for r, p in zip(E.comp[-3:], hp): r['Holm校正後p'] = p
    Rn = [E.add_comp(f'{g} − {C}', '族群數量', 100, paired(E.at(g, 100, 'n'), E.at(C, 100, 'n')), '次要') for g in M]
    hn = holm([R['p'] for R in Rn])
    for r, p in zip(E.comp[-3:], hn): r['Holm校正後p'] = p
    sec = {(g, k): E.add_comp(f'{g} − {C}', NAME[k], 100, paired(E.at(g, 100, k), E.at(C, 100, k)), '次要')
           for g, k in [('穩定性', 'pM'), ('分裂性', 'pM'), ('分裂性', 'ends01'), ('分裂性', 'dist50'), ('分裂性', 'sdc'), ('方向性', 'sdc')]}
    chg = {g: E.add_comp(f'{g}：第100代 − 第0代', NAME['sdc'], 100, paired(E.at(g, 100, 'sdc'), E.at(g, 0, 'sdc')), '補充') for g in E.groups}
    rows = []
    for g in E.groups:
        for s in E.seeds:
            d = df[(df.group == g) & (df.seed == s)]; r = d[d.t == 100].iloc[0]; b = r['bim']
            both = r.minEnd >= .1
            rows.append({'組別': g, '種子': s, '第100代平均體色': r.c, '淺色比例': r.pL, '中間型比例': r.pM, '深色比例': r.pD,
                         '第100代型態（補充定義）': '兩端並存（各至少 10%）' if both and r.pM < 1 / 3 else '集中在深色端' if r.pD > .5 else '集中在淺色端' if r.pL > .5 else '中間或分散',
                         '模型的雙峰判斷（1 雙峰、0.5 不確定、0 沒有、空白 NA）': b, '第0–100代曾被判定為雙峰（1＝是）': int((d.bim == 1).any())})
    TY = pd.DataFrame(rows); E.csv('final_distribution_type.csv', rows); write_dists(E)
    tp = TY.groupby(['組別', '第100代型態（補充定義）']).size().unstack(fill_value=0).reindex(E.groups)
    ever = TY.groupby('組別')['第0–100代曾被判定為雙峰（1＝是）'].sum(); bim = {g: [int((q == 1).sum()), int((q == .5).sum()), int((q == 0).sum()), int(q.isna().sum())] for g, q in TY.groupby('組別')['模型的雙峰判斷（1 雙峰、0.5 不確定、0 沒有、空白 NA）']}
    selrate = {g: float((df[(df.group == g) & df.t.between(50, 99)].sel / df[(df.group == g) & df.t.between(50, 99)].n).groupby(df.seed).mean().mean()) for g in M}
    # 圖
    fig, axs = new(10.4, 8.4, 4, 5, sharex=True, sharey=True)
    for i, g in enumerate(E.groups):
        for j, t in enumerate(T):
            P, _ = color_props(E, g, t); ax = axs[i, j]; ax.bar(np.arange(20) * 5 + 2.5, P.mean(0) * 100, width=4.3, color=COL[g]); ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.set_xticks([0, 50, 100])
            if i == 0: ax.set_title(f'第 {t} 代', fontsize=12.5)
            if j == 0: ax.set_ylabel(f'{g}\n（n＝{len(P)}）', fontsize=12.5)
    fig.supxlabel('體色（0 淺–100 深）', fontsize=12.5); fig.supylabel('個體比例（%）', fontsize=12.5)
    for ax in axs[3]:
        for lab, ha in zip(ax.get_xticklabels(), ('left', 'center', 'right')): lab.set_ha(ha)
    E.save(fig, 'exp1_體色分布_各代.png', '三種選汰把體色分布帶往不同的形狀', f'每格寬 5；長條＝30 個種子的平均比例（沒有誤差線）；四組都沒有天敵，選汰強度 50%；\n{SEED_NOTE}',
           '分裂性那一列看起來兩端都有，其實是 30 個種子平均的結果，單一種子幾乎都只剩一端')
    from matplotlib.colors import LinearSegmentedColormap
    cm = LinearSegmentedColormap.from_list('b', ['#ffffff', '#cce3fd', '#84b9f3', '#338ced', '#1757ac', '#0e3d7e'])
    fig, axs = new(9.6, 7.4, 1, 2)
    for ax, g in zip(axs, [C, '分裂性']):
        P, sd = color_props(E, g, 100); o = np.argsort((P * (np.arange(20) * 5 + 2.5)).sum(1)); im = ax.imshow(P[o] * 100, aspect='auto', cmap=cm, vmin=0, vmax=100, extent=[0, 100, len(P), 0], interpolation='nearest')
        ax.set_yticks(np.arange(len(P)) + .5); ax.set_yticklabels(sd[o], fontsize=8.5); ax.grid(False); ax.tick_params(axis='y', length=0)
        ax.set_xlabel('體色（0 淺–100 深，每 5 一格）'); ax.set_title(f'{g}（n＝{len(P)}）', fontsize=13)
    axs[0].set_ylabel('種子（依平均體色排序）'); cb = fig.colorbar(im, ax=axs, shrink=.7, pad=.02); cb.set_label('該格的個體比例（%）'); cb.outline.set_visible(False)
    nb = int(tp.loc['分裂性'].get('兩端並存（各至少 10%）', 0))
    E.save(fig, 'exp1_分裂性_各種子第100代分布.png', f'分裂性選汰：30 個種子中有 {30-nb} 個最後只剩下一端', f'每一列是一個種子第 100 代的體色分布，顏色越深＝該格個體越多；{SEED_NOTE}', f'只有 {nb} 個種子兩端還各有至少 10% 的個體')
    for key, yl, fn, ttl, k, dec in [('c', '平均體色（0 淺–100 深）', 'exp1_平均體色.png', '方向性選汰讓平均體色往偏好的深色移動', 1, 1),
                                     ('sdc', '體色表現型標準差', 'exp1_體色表現型標準差.png', '穩定性選汰擋住了變異的增加，但沒有讓它低於起始值', 1, 1),
                                     ('ends', '兩端個體比例（%，體色 <33.3 或 >66.7）', 'exp1_兩端比例.png', '兩端比例升高不等於兩端並存：方向性組也到 99%', 100, 0),
                                     ('n', '族群數量（隻）', 'exp1_族群數量.png', '四組的族群後來都變小，穩定性選汰組最少', 1, 0)]:
        fig, ax = new(); E.band(ax, key, k=k, dec=dec); ax.set_xlabel(XG); ax.set_ylabel(yl); ax.set_ylim(bottom=0) if key in ('n', 'sdc') else None
        E.save(fig, fn, ttl, BAND_NOTE + '；四組都沒有天敵')
    fig, axs = new(13.5, 5.4, 1, 3)
    for ax, (g, k), R, yl in zip(axs, prim, Rp, ['平均體色（0 淺–100 深）', '體色表現型標準差', '兩端個體比例（%）']):
        kk = FM[k][1]; paired_panel(ax, E.at(g, 100, k), E.at(C, 100, k), g, C, yl, R, k, kk); ax.set_title(stat_sub(R, k), fontsize=10.5, color=INK2, loc='left')
    E.save(fig, 'exp1_主要指標配對比較.png', '三個主要指標（第 100 代）：每種選汰都和對照組有明顯差異', PAIR_NOTE)
    ext, an = anomalies(E, ['c', 'sdc', 'bim'])
    design = ('四組都沒有天敵（起始天敵數 0），只有「指定選汰模式」不同：無指定選汰、方向性（偏好深色）、穩定性（目標體色 50）、分裂性（最不利的中間體色 50），選汰強度都是 50%。其他用預設值。\n\n'
              '食物競爭在四組都存在，所以「無指定選汰」不等於沒有天擇。這一組和實驗二的「無天敵」組設定與種子完全相同，是同一批模擬。')
    res = ('## 主要結果（第 100 代，和無指定選汰配對）\n\n' + '\n'.join(f'- {g}，{NAME[k]}：{line(R, k, h)}。' for (g, k), R, h in zip(prim, Rp, hp)) +
           '\n\n## 次要結果\n\n' + '\n'.join(f'- {g}，族群數量：{line(R, "n", h)}。' for g, R, h in zip(M, Rn, hn)) + '\n' + '\n'.join(f'- {g}，{NAME[k]}：{line(R, k)}。' for (g, k), R in sec.items()) +
           '\n\n## 補充（計畫之後加入）\n\n### 各組自己和起始族群相比，體色表現型標準差的變化\n\n' + '\n'.join(f'- {g}：{line(R, "sdc")}。' for g, R in chg.items()) +
           f'\n\n### 第 100 代的分布型態（種子數）\n\n{tp.to_markdown()}\n\n「兩端並存」的定義：淺色（<33.3）和深色（>66.7）各至少 10%，而且中間型少於三分之一。\n\n'
           '### 模型本身的雙峰判斷（第 100 代，種子數）\n\n| 組別 | 雙峰 | 不確定 | 沒有雙峰 | NA | 第 0–100 代曾經雙峰 |\n|---|---|---|---|---|---|\n' +
           '\n'.join(f'| {g} | ' + ' | '.join(map(str, bim[g])) + f' | {int(ever[g])} |' for g in E.groups) +
           '\n\nNA 是因為模型只用「沒有到達 0 或 100」的個體判斷雙峰，少於 50 隻就不判斷。選汰很強時多數個體堆在邊界，所以多半是 NA，要直接看分布。\n\n'
           '### 第 50–99 代每代被指定選汰淘汰的比例（平均）\n\n' + '、'.join(f'{g} {v*100:.1f}%' for g, v in selrate.items()) + '。\n\n'
           f'## 異常紀錄\n\n- 族群滅絕：{ext} 個種子；模擬中斷：0。\n' + '\n'.join(an))
    E.write(notes(E, '方向性、穩定性及分裂性天擇，會如何改變族群的體色分布？', design, res, files='- `final_distribution_type.csv`：每個種子第 100 代的分布型態。\n'))
    for (g, k), R, h in zip(prim, Rp, hp): keep(f'exp1.主要.{g}.{k}', R, holm=h)
    for g, R, h in zip(M, Rn, hn): keep(f'exp1.次要.{g}.n', R, holm=h)
    for (g, k), R in sec.items(): keep(f'exp1.次要.{g}.{k}', R)
    for g, R in chg.items(): keep(f'exp1.補充.{g}.sdc變化', R)
    for g in E.groups:
        for t in T: keep(f'exp1.平均.{g}.{t}', **{k: describe(E.at(g, t, k)) for k in ['c', 'sdc', 'ends', 'n', 'pL', 'pM', 'pD']})
    keep('exp1.型態', 型態=tp.to_dict('index'), 曾雙峰={g: int(ever[g]) for g in E.groups}, 模型雙峰=bim, 選汰死亡比例=selrate, 滅絕=ext)
    return E


# ================= 實驗二 =================
def exp2():
    E = Exp('exp2', 'exp2_天敵與保護色'); A, B = '有天敵', '無天敵'; T = [0, 25, 50, 75, 100]; df = E.df
    E.add_summary(['D', 'c', 'sdc', 'mm', 'n', 'np', 'pred', 'starve'], T)
    R = E.add_comp(f'{A} − {B}', NAME['D'], 100, paired(E.at(A, 100, 'D'), E.at(B, 100, 'D')), '主要')
    sec = {k: E.add_comp(f'{A} − {B}', NAME[k], 100, paired(E.at(A, 100, k), E.at(B, 100, k)), '次要') for k in ['sdc', 'mm', 'n']}
    x = E.per_seed(A, 'np', 0, 99); y = E.at(A, 0, 'D') - E.at(A, 100, 'D'); rho, pr = stats.spearmanr(x, y); rng = np.random.default_rng(RNG_SEED); ix = rng.integers(0, 30, (10000, 30))
    bs = [stats.spearmanr(x[i], y[i])[0] for i in ix]; rl, rh = np.percentile(bs, [2.5, 97.5])
    E.csv('association.csv', [{'分析': '有天敵組：各種子第 0–99 代平均天敵數 vs D 的下降量（第 0 代 D − 第 100 代 D）', '方法': 'Spearman 等級相關（以種子為單位；觀察性，不能推論因果）', '種子數': 30, 'rho': rho, 'p': pr, 'bootstrap 95%下限': rl, 'bootstrap 95%上限': rh}])
    write_dists(E); first = next(t for t in range(101) if E.agg(A, 'D')['mean'].iloc[t] < 5)
    for key, yl, fn, ttl, dec in [('c', '平均體色（0 淺–100 深）', 'exp2_平均體色.png', f'有天敵時，平均體色約 25 代就接近背景', 1), ('D', 'D＝|平均體色 − 背景 25|', 'exp2_D_各代.png', '有天敵組和背景的差距比較小', 1),
                                  ('sdc', '體色表現型標準差', 'exp2_體色表現型標準差.png', '有天敵時，體色的變異比較小', 1)]:
        fig, ax = new(); E.band(ax, key, dec=dec); ax.set_xlabel(XG); ax.set_ylabel(yl)
        if key == 'c': ref(ax, 25, '背景 25', x=.01, va='top')
        else: ax.set_ylim(bottom=0)
        E.save(fig, fn, ttl, BAND_NOTE)
    fig, axs = new(10.4, 4.8, 1, 2); E.band(axs[0], 'np', groups=[A], dec=1); E.band(axs[1], 'n', dec=0)
    for ax, yl in zip(axs, ['天敵數量（隻）', '蟲的族群數量（隻）']): ax.set_xlabel(XG); ax.set_ylabel(yl); ax.set_ylim(bottom=0)
    E.save(fig, 'exp2_天敵與族群數量.png', '天敵先增加再減少；有天敵的族群比較小', BAND_NOTE)
    fig, ax = new(6.6, 5.6); paired_panel(ax, E.at(A, 100, 'D'), E.at(B, 100, 'D'), A, B, 'D＝|平均體色 − 背景 25|（第 100 代）', R, 'D'); ax.set_title(stat_sub(R, 'D'), fontsize=11, color=INK2, loc='left'); E.save(fig, 'exp2_D配對比較_第100代.png', '第 100 代：有天敵組更接近背景', PAIR_NOTE.replace('；', '；\n', 1))
    fig, ax = new(7.4, 5.2); ax.scatter(x, y, color=BLUE, s=44, edgecolor='white', linewidth=.8, zorder=3); ax.set_xlabel('第 0–99 代的平均天敵數（隻）'); ax.set_ylabel('D 的下降量（第 0 代 − 第 100 代）')
    E.save(fig, 'exp2_天敵數與D下降.png', '看不出天敵數量和體色變化有關聯', f'每個點是「有天敵」組的一個種子（n＝30）；觀察性分析，不能推論因果；{SEED_NOTE}', f'Spearman ρ＝{num(rho, 2)}（bootstrap 95% {num(rl, 2)} 到 {num(rh, 2)}），{pp(pr)}')
    ext, an = anomalies(E, ['c', 'D']); z = int((df[df.group == A].np == 0).sum()); worse = [int(s) for s, a, b in zip(E.seeds, E.at(A, 100, 'D'), E.at(B, 100, 'D')) if a > b]
    design = ('有天敵（起始 5 隻，預設值）對無天敵（0 隻），背景 25，起始平均體色 50。其他用預設值。\n\n無天敵組仍有食物競爭等天擇，不能稱為完全沒有天擇。\n\n'
              '「有天敵」組和實驗六的「突變率 4%」組設定與種子完全相同；「無天敵」組和實驗一的「無指定選汰」組也是。它們是同一批模擬，不是獨立的證據。')
    res = (f'## 主要結果（第 100 代）\n\n- D＝|平均體色 − 背景|：{line(R, "D")}。\n\n## 次要結果（第 100 代）\n\n' + '\n'.join(f'- {NAME[k]}：{line(r, k)}。' for k, r in sec.items()) +
           f'\n- 天敵數量與體色變化的關聯（觀察性）：各種子第 0–99 代平均天敵數和 D 下降量的 Spearman ρ＝{num(rho, 3)}（bootstrap 95% {num(rl, 2)} 到 {num(rh, 2)}），{pp(pr)}，n＝30。區間很寬，不能說沒有關聯，只能說看不出來。\n\n'
           f'## 異常紀錄\n\n- 族群滅絕：{ext} 個種子；模擬中斷：0。\n- 有天敵組：天敵數量降到 0 的有 {z} 個（單位：種子 × 代）。\n- 和整體方向相反（有天敵的 D 反而較大）的種子：{"、".join(map(str, worse)) or "無"}，保留在分析中。\n' + '\n'.join(an))
    E.write(notes(E, '天敵是否會促使族群體色逐漸接近環境背景？', design, res, files='- `association.csv`：天敵數量與 D 下降量的相關。\n'))
    keep('exp2.主要.D', R); [keep(f'exp2.次要.{k}', r) for k, r in sec.items()]; keep('exp2.相關', rho=rho, p=pr, lo=rl, hi=rh)
    for g in E.groups:
        for t in T: keep(f'exp2.平均.{g}.{t}', **{k: describe(E.at(g, t, k)) for k in ['c', 'D', 'sdc', 'mm', 'n', 'np']})
    keep('exp2.其他', D平均首次小於5的代=first, 天敵數最多的代=int(E.agg(A, 'np')['mean'].idxmax()), 天敵數最多=float(E.agg(A, 'np')['mean'].max()), 反方向種子=worse, 滅絕=ext)
    return E


# ================= 實驗四 =================
def exp4():
    E = Exp('exp4', 'exp4_族群大小與遺傳漂變'); S, L = '小族群', '大族群'; T = [0, 25, 50, 75, 100]; df = E.df
    E.add_summary(['c', 'sdc', 'gA', 'n', 'survivors', 'r'], T)
    dS, dL = E.at(S, 100, 'c') - E.at(S, 0, 'c'), E.at(L, 100, 'c') - E.at(L, 0, 'c')
    R = E.add_comp(f'{S} − {L}', '|第100代平均體色 − 第0代平均體色|', 100, paired(np.abs(dS), np.abs(dL)), '主要')
    rpm, ppm = stats.pearsonr(dS + dL, dS - dL); sS, sL = dS.std(ddof=1), dL.std(ddof=1); rng = np.random.default_rng(RNG_SEED); ix = rng.integers(0, 30, (10000, 30))
    rat = dS[ix].std(1, ddof=1) / dL[ix].std(1, ddof=1); lo, hi = np.percentile(rat, [2.5, 97.5])
    ret = {g: E.at(g, 100, 'gA') / E.at(g, 0, 'gA') for g in (S, L)}; rs = {g: E.at(g, 100, 'sdc') / E.at(g, 0, 'sdc') for g in (S, L)}
    Rg = E.add_comp(f'{S} − {L}', '等位基因效應值標準差保留比例（第100代÷第0代）', 100, paired(ret[S], ret[L]), '次要')
    Rs = E.add_comp(f'{S} − {L}', '體色表現型標準差保留比例（第100代÷第0代）', 100, paired(rs[S], rs[L]), '次要')
    ne = {g: float(np.median(1 / (2 * (1 - ret[g] ** (2 / 100))))) for g in (S, L)}
    rch = {g: E.add_comp(f'{g}：第100代 − 第0代', '平均抗病力', 100, paired(E.at(g, 100, 'r'), E.at(g, 0, 'r')), '次要（限制說明）') for g in (S, L)}
    sg = {S: E.add_comp(f'{S}：第100代 − 第0代', '平均體色（保留正負號）', 100, paired(E.at(S, 100, 'c'), E.at(S, 0, 'c')), '補充'), L: E.add_comp(f'{L}：第100代 − 第0代', '平均體色（保留正負號）', 100, paired(E.at(L, 100, 'c'), E.at(L, 0, 'c')), '補充')}
    # 補充：把實際的遺傳變異流失量代入中性理論，預測體色改變量的標準差 sqrt(2F·VA)，F＝1−保留比例²，VA＝第0代體色變異數
    th = {g: math.sqrt(2 * np.mean(1 - ret[g] ** 2) * np.mean(E.at(g, 0, 'sdc') ** 2)) for g in (S, L)}
    sdci = {g: (d.std(ddof=1) * math.sqrt(29 / stats.chi2.ppf(.975, 29)), d.std(ddof=1) * math.sqrt(29 / stats.chi2.ppf(.025, 29))) for g, d in ((S, dS), (L, dL))}
    welch = stats.ttest_ind(np.abs(dS), np.abs(dL), equal_var=False).pvalue; bf = stats.levene(dS, dL, center='median').pvalue
    pop = []
    for g, K, n0 in [(S, 100, 50), (L, 300, 300)]:
        d = df[(df.group == g) & (df.t >= 1)]; m = describe(d.groupby('seed')['n'].mean())
        pop.append({'組別': g, '負載力 K': K, '起始數量': n0, '第1–100代平均數量': m['mean'], '95%信賴區間下限': m['lo'], '95%信賴區間上限': m['hi'], '最小': int(d.n.min()), '最大': int(d.n.max()),
                    '平均數量÷K': m['mean'] / K, '子代上限（1.5K）': 1.5 * K, '達到子代上限的比例': float((d.n == 1.5 * K).mean()), '滅絕種子數': int(E.meta[E.meta['組別'] == g]['滅絕於第幾代'].notna().sum())})
    POP = pd.DataFrame(pop); E.csv('population_size.csv', pop); sep = (df[df.group == L].groupby('t').n.min() - df[df.group == S].groupby('t').n.max())
    E.csv('variance_test.csv', [{'比較': '兩組體色改變量（第100代−第0代，保留正負號）在種子之間的標準差', '方法': 'Pitman–Morgan 配對變異數檢定', '種子數': 30, '小族群標準差': sS, '大族群標準差': sL, '比值（小÷大）': sS / sL, '比值bootstrap 95%下限': lo, '比值bootstrap 95%上限': hi, 'r（和與差）': rpm, 'p': ppm,
                                 'Brown–Forsythe p（穩健性檢查）': bf, '中性理論預測標準差（小）': th[S], '中性理論預測標準差（大）': th[L]}])
    extS, extL = pop[0]['滅絕種子數'], pop[1]['滅絕種子數']; npsum = int(df.np.abs().sum()); selsum = int(df.sel.fillna(0).sum()); kmax = float(df.k.abs().max()); vz = float(max((df.v - 1).abs().max(), (df.z - 1).abs().max())); mut = int(df.mutA.fillna(0).sum()); write_dists(E)
    fig, axs = new(10, 5, 1, 2, sharey=True)
    for ax, g, tx in zip(axs, (S, L), ('起始 50、負載力 100', '起始 300、負載力 300')):
        d = df[df.group == g]
        for _, q in d.groupby('seed'): ax.plot(q.t, q.c, color=COL[g], lw=1, alpha=.5)
        a = E.agg(g, 'c'); ax.plot(a.index, a['mean'], color=INK, lw=2.4); ax.annotate('30 個種子的平均', xy=(62, a['mean'].iloc[62]), xytext=(0, 9), textcoords='offset points', fontsize=11, ha='center', bbox=dict(fc='white', ec='none', alpha=.85, pad=1.5))
        ax.set_title(f'{g}：{tx}（n＝30）', fontsize=13, loc='left'); ax.set_xlabel(XG); ax.set_ylim(0, 100)
        dl = dS if g == S else dL; ax.annotate(f'第 100 代改變量的標準差 {dl.std(ddof=1):.1f}', xy=(.02, .04), xycoords='axes fraction', fontsize=11.5, color=INK)
    axs[0].set_ylabel('平均體色（0 淺–100 深）')
    E.save(fig, 'exp4_各種子平均體色軌跡.png', '體色沒有被選汰時仍會隨機改變，小族群散得比較開', f'每條細線是一個種子；沒有天敵、指定選汰與突變，速度和體型凍結，交配不看體色；\n{SEED_NOTE}', '兩組的平均都停在 50 附近：改變沒有固定方向，是遺傳漂變的特徵')
    fig, ax = new(8.6, 5); its = []
    for g, K in ((L, 300), (S, 100)):
        d = df[df.group == g].groupby('t').n.agg(['mean', 'min', 'max']); ax.fill_between(d.index, d['min'], d['max'], color=COL[g], alpha=.16, lw=0); ax.plot(d.index, d['mean'], color=COL[g], lw=2); its.append((100, d['mean'].iloc[-1], f'{g}：{d["mean"].iloc[-1]:.0f} 隻', COL[g])); ref(ax, K, f'{g}的負載力 {K}', x=.5, ha='center')
    ax.set_ylim(0, 480); ax.set_xlabel(XG); ax.set_ylabel('族群數量（隻，每代開始時）'); end_labels(ax, its)
    E.save(fig, 'exp4_族群數量.png', '兩組的實際族群數量始終沒有重疊，而且都高於負載力', f'線＝30 個種子的平均（n＝30）；帶狀範圍＝所有種子的最小到最大值；虛線＝設定的環境負載力；{SEED_NOTE}')
    fig, ax = new(8.6, 4.8); bins = np.arange(-50, 51, 5); w = 2.1
    for g, d, o in ((S, dS, -1.15), (L, dL, 1.15)): h, _ = np.histogram(d, bins); ax.bar(bins[:-1] + 2.5 + o, h, width=w, color=COL[g], label=f'{g}（n＝30，標準差 {d.std(ddof=1):.1f}）')
    ax.set_xlabel('體色改變量（第 100 代 − 第 0 代；負＝變淺、正＝變深；每 5 一格）'); ax.set_ylabel('種子數（個）'); ax.legend(loc='upper left')
    E.save(fig, 'exp4_體色改變量分布.png', '變深和變淺都有，小族群改變得比較多', f'每個種子一個值；{SEED_NOTE}')
    FM['absd'] = ('', 1, 1); fig, ax = new(6.6, 5.6); paired_panel(ax, np.abs(dS), np.abs(dL), S, L, '|第 100 代 − 第 0 代平均體色|', R, 'absd'); ax.set_title(stat_sub(R, 'absd'), fontsize=11, color=INK2, loc='left')
    E.save(fig, 'exp4_體色改變量配對比較.png', '小族群的體色隨機改變得比較多', PAIR_NOTE.replace('；', '；\n', 1))
    fig, ax = new(); E.band(ax, 'gA', dec=2); ax.set_ylim(bottom=0); ax.set_xlabel(XG); ax.set_ylabel('體色等位基因效應值標準差')
    E.save(fig, 'exp4_遺傳效應值標準差.png', '沒有突變補充時，小族群的遺傳變異流失得比較快', BAND_NOTE)
    ext, an = anomalies(E, ['c', 'sdc', 'gA'])
    design = ('- 小族群：起始 50 隻、環境負載力 100（網頁能設的最小值）。\n- 大族群：起始 300 隻、環境負載力 300。\n\n兩組相同的控制條件：沒有天敵、沒有指定選汰、突變率 0、速度與體型差異 0（配合突變率 0，兩者都凍結在 1.0）、擇偶挑剔度 0（交配不看體色）、沒有屏障與外地遷入。\n\n'
              '兩組起始隻數不同，所以同一個種子編號的起始族群並不相同；配對只代表使用同樣的種子編號，因此另外附上不配對的檢定當穩健性檢查。')
    pt = '| | 小族群 | 大族群 |\n|---|---|---|\n' + '\n'.join(f'| {a} | {f(pop[0][b])} | {f(pop[1][b])} |' for a, b, f in [('設定：起始數量', '起始數量', str), ('設定：環境負載力 K', '負載力 K', str), ('實際：第 1–100 代平均數量', '第1–100代平均數量', lambda v: f'{v:.1f}'), ('實際：最小（所有種子）', '最小', str), ('實際：最大（所有種子）', '最大', str),
                                                                                      ('實際平均 ÷ K', '平均數量÷K', lambda v: f'{v:.2f}'), ('模型的子代上限 1.5K', '子代上限（1.5K）', lambda v: f'{v:.0f}'), ('剛好達到子代上限的比例', '達到子代上限的比例', lambda v: f'{v*100:.1f}%'), ('滅絕的種子數', '滅絕種子數', str)])
    res = (f'## 實際族群數量\n\n{pt}\n\n- 每一代，大族群的最小值都大於小族群的最大值；最接近時還差 {int(sep.min())} 隻（第 {int(sep.idxmin())} 代）。兩組在整個實驗期間確實維持不同的規模。\n'
           '- 負載力不等於族群數量：它決定的是每代食物量（1.45×K 份）和子代上限（1.5×K 隻）。這個實驗的蟲速度與體型固定在 1.0，每隻只需要約 1.0–1.1 份食物，所以實際數量高於 K。\n\n'
           f'## 主要結果\n\n- |第 100 代平均體色 − 第 0 代平均體色|：{line(R, "absd")}。不配對的 Welch t 檢定 {pp(welch)}。\n\n## 次要結果\n\n'
           f'- 體色改變量（保留正負號）在種子之間的標準差：小族群 {sS:.1f}、大族群 {sL:.1f}，比值 {sS/sL:.2f}（bootstrap 95% {lo:.2f} 到 {hi:.2f}）；Pitman–Morgan {pp(ppm)}，Brown–Forsythe {pp(bf)}。\n'
           f'- 等位基因效應值標準差保留比例：小族群 {ret[S].mean()*100:.1f}%、大族群 {ret[L].mean()*100:.1f}%；{line(Rg, "ret")}。\n- 體色表現型標準差保留比例：小族群 {rs[S].mean()*100:.1f}%、大族群 {rs[L].mean()*100:.1f}%；{line(Rs, "ret")}。\n'
           f'- 有效族群大小（由遺傳變異流失的速度推估，中位數，探索性）：小族群約 {ne[S]:.0f}、大族群約 {ne[L]:.0f}。\n- 族群滅絕：小族群 {extS}/30、大族群 {extL}/30，沒有差異可以檢定。\n\n'
           f'## 體色有沒有受到其他選擇作用\n\n- 直接作用：沒有。各代天敵數合計 {npsum}、指定選汰淘汰合計 {selsum}、突變合計 {mut}、擇偶挑剔度最大值 {kmax:.0f}；速度與體型偏離 1.0 最多 {vz:.0e}。\n'
           + '\n'.join(f'- 平均方向（補充）：{g}第 100 代 − 第 0 代平均體色 {line(sg[g], "dc")}。' for g in (S, L)) + ' 兩組都看不出固定方向。\n'
           f'- 和中性理論比較（補充）：把實際的遺傳變異流失量代入「純漂變」的公式 √(2F·V_A)，預測改變量的標準差是小族群 {th[S]:.1f}、大族群 {th[L]:.1f}；實際是 {sS:.1f}（95% 信賴區間 {sdci[S][0]:.1f}–{sdci[S][1]:.1f}）和 {sL:.1f}（{sdci[L][0]:.1f}–{sdci[L][1]:.1f}），彼此相符。\n'
           '- **限制：抗病力的起始差異無法歸零**。網頁沒有這個設定，起始標準差固定是 0.08。抗病力會增加食物需求，所以仍受到天擇：'
           + '；'.join(f'{g}平均抗病力 {num(rch[g]["diff"], 3, True)}（95% 信賴區間 {num(rch[g]["lo"], 3, True)} 到 {num(rch[g]["hi"], 3, True)}）' for g in (S, L)) +
           '。抗病力和體色在不同的基因座，沒有連鎖，不會直接推動體色；但它讓留下後代的機會更不平均，也可能和某些體色基因碰巧一起被留下，所以不能把體色變化百分之百歸因於漂變。\n- 兩組的負載力不同，食物總量也不同，所以比較的是「族群規模的設定」，不是只改變一個數字。\n\n'
           f'## 異常紀錄\n\n- 族群滅絕：{ext} 個種子；模擬中斷：0。\n' + '\n'.join(an))
    E.write(notes(E, '不同族群規模是否會影響隨機遺傳變化的程度？', design, res, files='- `population_size.csv`：設定的負載力與實際族群數量。\n- `variance_test.csv`：兩組體色改變量的變異數比較。\n'))
    keep('exp4.主要.absd', R, welch=welch); keep('exp4.次要.gA保留', Rg, 小=ret[S].mean(), 大=ret[L].mean()); keep('exp4.次要.sdc保留', Rs, 小=rs[S].mean(), 大=rs[L].mean())
    keep('exp4.變異數', 小=sS, 大=sL, 比=sS / sL, lo=lo, hi=hi, p=ppm, bf=bf, 理論小=th[S], 理論大=th[L], 小CI=[float(v) for v in sdci[S]], 大CI=[float(v) for v in sdci[L]]); keep('exp4.Ne', 小=ne[S], 大=ne[L]); keep('exp4.族群', 小=pop[0], 大=pop[1], 最小差=int(sep.min()))
    for g in (S, L): keep(f'exp4.抗病力.{g}', rch[g]); keep(f'exp4.補充.方向.{g}', sg[g])
    return E


# ================= 實驗五 =================
def exp5():
    E = Exp('exp5', 'exp5_地理隔離與族群分化'); W, N = '有屏障', '無屏障'; T = [0, 25, 50, 75, 99, 100, 101, 105, 110, 120]
    gf = pd.concat([pd.DataFrame(json.load(open(os.path.join(RAW, f'exp5_geneflow_{x}.json'), encoding='utf8'))) for x in ('wall', 'nowall')])[['group', 'seed', 't', 'moved', 'mo2', 'fa2', 'm']]
    E.df = E.df.merge(gf, on=['group', 'seed', 't'], how='left'); df = E.df; df['m'] = pd.to_numeric(df['m'], errors='coerce')
    E.add_summary(['cL', 'cR', 'gap', 'Q', 'localAdapt', 'nL', 'nR', 'n', 'mig', 'cross', 'crossProp', 'RI', 'RIs', 'moved', 'm', 'k', 'np'], T)
    R = E.add_comp(f'{W} − {N}', NAME['gap'], 100, paired(E.at(W, 100, 'gap'), E.at(N, 100, 'gap')), '主要')
    sec = {k: E.add_comp(f'{W} − {N}', NAME[k], 100, paired(E.at(W, 100, k), E.at(N, 100, k)), '次要') for k in ['Q', 'localAdapt', 'nL', 'nR']}
    Rx = E.add_comp(f'{W} − {N}', '跨區交配比例（第0–99代平均）', '0–99', paired(E.per_seed(W, 'crossProp', 0, 99), E.per_seed(N, 'crossProp', 0, 99)), '次要')
    Rm = E.add_comp(f'{W} − {N}', '跨區基因流比例m（第0–99代平均）', '0–99', paired(E.per_seed(W, 'm', 0, 99), E.per_seed(N, 'm', 0, 99)), '補充')
    rem = {(g, k, t): E.add_comp(f'{g}：第{t}代 − 第100代', NAME[k], t, paired(E.at(g, t, k), E.at(g, 100, k)), '次要（移除屏障後）') for g in (W, N) for k in ('gap', 'Q') for t in (105, 110, 120)}
    did = {k: E.add_comp(f'（{W}第120−100代）−（{N}第120−100代）', NAME[k], 120, paired(E.at(W, 120, k) - E.at(W, 100, k), E.at(N, 120, k) - E.at(N, 100, k)), '次要（移除屏障後）') for k in ('gap', 'Q')}
    iso = {g: E.add_comp(f'{g}：第100–119代平均 − 0', NAME['RIs'], '100–119', onesample(E.per_seed(g, 'RIs', 100, 119)), '次要（生殖隔離）') for g in (W, N)}
    R120 = E.add_comp(f'{W} − {N}', NAME['gap'], 120, paired(E.at(W, 120, 'gap'), E.at(N, 120, 'gap')), '補充')
    kk = {g: describe(E.at(g, 120, 'k')) for g in (W, N)}; flow = {}
    for g in (W, N):
        for lab, a, b in (('第 0–99 代', 0, 99), ('第 100–119 代', 100, 119)): flow[(g, lab)] = {k: describe(E.per_seed(g, k, a, b)) for k in ('mig', 'moved', 'cross', 'crossProp', 'RI', 'RIs', 'm')}
    FL = [{'組別': g, '期間': lab, **{f'{NAME[k]}：{x}': v[k][y] for k in v for x, y in (('平均', 'mean'), ('標準差', 'sd'), ('種子數', 'n'))}} for (g, lab), v in flow.items()]; E.csv('gene_flow.csv', FL); write_dists(E)
    LR, RC = ORANGE, BLUE; fig, axs = new(10.4, 5.2, 1, 2, sharey=True)
    for ax, g in zip(axs, (W, N)):
        its = []
        for k, c, lab in (('cR', RC, '右區'), ('cL', LR, '左區')):
            d = E.agg(g, k); ax.fill_between(d.index, d['mean'] - d['h'], d['mean'] + d['h'], color=c, alpha=.14, lw=0); ax.plot(d.index, d['mean'], color=c, lw=2); its.append((120, d['mean'].iloc[-1], f'{lab}：{d["mean"].iloc[-1]:.0f}', c))
        ref(ax, 85, '右區背景 85', va='bottom'); ref(ax, 15, '左區背景 15', va='top'); ax.set_ylim(0, 100); ax.set_xlabel(XG); ax.set_title({W: '有屏障，第 100 代移除（n＝30）', N: '無屏障（n＝30）'}[g], fontsize=13, loc='left')
        if g == W: vline(ax, 100, '移除屏障')
        end_labels(ax, its)
    axs[0].set_ylabel('區域平均體色（0 淺–100 深）')
    E.save(fig, 'exp5_左右平均體色.png', '有屏障時左右兩區的體色差得更遠；移除屏障後又靠近', f'線＝30 個種子的平均；帶狀範圍＝平均的 95% 信賴區間（t 分布）；有屏障時遷徙率 0.5%；\n種子 506 的右區曾經沒有蟲，那幾代右區 n＝29；{SEED_NOTE}')
    for key, yl, fn, ttl, dec in [('gap', '左右平均體色差距 |左區 − 右區|', 'exp5_左右差距.png', '左右差距：有屏障時較大，移除屏障後下降', 1), ('Q', '左右區域體色差異 η²（0–1）', 'exp5_eta2.png', '體色變異中由「左右區」解釋的比例，趨勢相同', 2)]:
        fig, ax = new(9, 5); E.band(ax, key, dec=dec); ax.set_ylim(bottom=0); vline(ax, 100, '有屏障組移除屏障'); ax.set_xlabel(XG); ax.set_ylabel(yl); E.save(fig, fn, ttl, BAND_NOTE)
    fig, axs = new(10.4, 4.8, 1, 2, sharey=True)
    for ax, g in zip(axs, (W, N)):
        its = []
        for k, c, lab in (('nR', RC, '右區'), ('nL', LR, '左區')):
            d = E.agg(g, k); ax.fill_between(d.index, d['mean'] - d['h'], d['mean'] + d['h'], color=c, alpha=.14, lw=0); ax.plot(d.index, d['mean'], color=c, lw=2); its.append((120, d['mean'].iloc[-1], f'{lab}：{d["mean"].iloc[-1]:.0f}', c))
        ax.set_ylim(bottom=0); ax.set_xlabel(XG); ax.set_title(g + '　n＝30', fontsize=13, loc='left'); vline(ax, 100, '移除屏障') if g == W else None; end_labels(ax, its)
    axs[0].set_ylabel('區域族群數量（隻）'); E.save(fig, 'exp5_左右族群數量.png', '左右兩區的族群數量相近，兩組之間也沒有明顯差別', BAND_NOTE)
    fig, ax = new(6.6, 5.6); paired_panel(ax, E.at(W, 100, 'gap'), E.at(N, 100, 'gap'), W, N, '左右平均體色差距（第 100 代）', R, 'gap'); ax.set_title(stat_sub(R, 'gap'), fontsize=11, color=INK2, loc='left'); E.save(fig, 'exp5_差距配對比較_第100代.png', '第 100 代：有屏障組的左右差距平均較大', PAIR_NOTE.replace('；', '；\n', 1))
    fig, ax = new(9, 5); E.band(ax, 'm', k=100, dec=1, t1=119); ax.set_ylim(bottom=0); vline(ax, 100, '有屏障組移除屏障'); ax.set_xlabel(XG); ax.set_ylabel('跨區基因流比例 m（%／代）')
    E.save(fig, 'exp5_跨區基因流.png', '屏障把左右之間的基因流降到約十分之一，移除後立刻恢復', BAND_NOTE + '\nm＝子代的基因來自「出生在另一側的親代」的比例')
    fig, ax = new(9, 5); d = E.agg(W, 'RIs', 100, 119); e = E.agg(N, 'RIs', 100, 119); E.band(ax, 'RIs', t0=100, t1=119, dec=2); ax.axhline(0, color=INK2, lw=1.2); ax.set_ylim(-.6, 1); ax.set_xticks([100, 105, 110, 115, 119]); ax.set_xlabel(XG); ax.set_ylabel('扣除距離後的跨區交配減少指數')
    ax.annotate('1＝完全不和另一區交配', xy=(.01, 1), xycoords=('axes fraction', 'data'), xytext=(0, -4), textcoords='offset points', va='top', fontsize=10.5, color=INK2); ax.annotate('0＝只受距離影響，沒有擇偶偏好', xy=(.01, -.36), xycoords=('axes fraction', 'data'), fontsize=10.5, color=INK2)
    E.save(fig, 'exp5_移除屏障後_跨區交配指數.png', '屏障移除後，看不出兩區的個體迴避彼此交配', f'線＝各種子的平均，帶狀範圍＝95% 信賴區間；每代可計算的種子數：有屏障組 {int(d["count"].min())}–{int(d["count"].max())}、無屏障組 {int(e["count"].min())}–{int(e["count"].max())}（跨區交配太少時是 NA）；{SEED_NOTE}')
    ext, an = anomalies(E, ['cL', 'cR', 'gap']); q = df[(df.nL == 0) | (df.nR == 0)]; reg = [f'- 區域族群消失：{g} 種子 {s}，{"右" if (v.nR == 0).any() else "左"}區在第 {int(v.t.min())}–{int(v.t.max())} 代之間共有 {len(v)} 代沒有蟲，之後由另一側遷入的個體重新建立族群。第 100 代仍有數值，保留在分析中。' for (g, s), v in q.groupby(['group', 'seed'])]
    n0 = {g: int((df[(df.group == g) & (df.t == 100)].cR < df[(df.group == g) & (df.t == 100)].cL).sum()) for g in (W, N)}; F = lambda v, k=1, d=2: f'{num(v["mean"]*k, d)}（± {num(v["sd"]*k, d)}）' if v['n'] else 'NA'
    design = ('左區背景 15（淺）、右區背景 85（深），起始平均體色 50。其他用預設值，包括 5 隻天敵。\n\n- 有屏障：第 0–99 代屏障開啟，每隻子代有 0.5% 的機率被移到另一側（和 V2.2 驗證相同）；第 100 代普查之後移除屏障，再跑 20 代。\n- 無屏障：全程沒有屏障，同樣跑到第 120 代，用來對照移除後的變化。遷徙率設定只在屏障開啟時有作用，對這一組沒有影響。')
    res = (f'## 主要結果（第 100 代，移除屏障之前）\n\n- 左右平均體色差距：{line(R, "gap")}。\n\n## 次要結果（第 100 代）\n\n' + '\n'.join(f'- {NAME[k]}：{line(r, k)}。' for k, r in sec.items()) +
           '\n\n## 基因交流（各種子先取期間平均，再算 30 個種子的平均 ± 標準差）\n\n| 組別 | 期間 | 遷徙機制移動的子代（隻／代） | 自己越過中線後繁殖的個體（隻／代） | 跨區交配（對／代） | 跨區交配比例（%） | 跨區交配減少指數 | 扣除距離後 | 跨區基因流 m（%） |\n|---|---|---|---|---|---|---|---|---|\n' +
           '\n'.join(f'| {g} | {lab} | {F(v["mig"])} | {F(v["moved"])} | {F(v["cross"])} | {F(v["crossProp"], 100, 1)} | {F(v["RI"])} | {F(v["RIs"], 1, 3)} | {F(v["m"], 100)} |' for (g, lab), v in flow.items()) +
           f'\n\n- 跨區基因流 m（補充指標）：{line(Rm, "m")}。\n- 跨區交配比例（第 0–99 代，次要）：有屏障組全部是 0，因為模型規定有屏障時只能和同側交配。這是設定造成的，不是演化出來的隔離。\n- m＝子代的基因來自「出生在另一側的親代」的比例，兩組用同一個定義，所以可以直接比較。\n\n'
           '## 移除屏障後\n\n' + '\n'.join(f'- {g}，{NAME[k]}，第 {t} 代 − 第 100 代：{line(r, k)}。' for (g, k, t), r in rem.items()) + '\n' + '\n'.join(f'- 差異中的差異，{NAME[k]}（有屏障組的變化 − 無屏障組的變化，第 100 到 120 代）：{line(r, k)}。' for k, r in did.items()) +
           f'\n- 第 120 代兩組的左右差距（補充）：{line(R120, "gap")}。\n\n## 有沒有生殖隔離\n\n' + '\n'.join(f'- {g}，第 100–119 代「扣除距離後的跨區交配減少指數」（和 0 比較，每個種子取平均）：{line(r, "RIs")}。' for g, r in iso.items()) +
           '\n- 第 120 代平均擇偶挑剔度（範圍 0–10）：' + '、'.join(f'{g} {kk[g]["mean"]:.2f}（95% 信賴區間 {kk[g]["lo"]:.2f}–{kk[g]["hi"]:.2f}）' for g in (W, N)) + '，沒有演化出明顯的偏好。\n- 結論：沒有足夠的證據支持生殖隔離。體色差異不等於新物種形成。\n\n'
           f'## 異常紀錄\n\n- 整個族群滅絕：{ext} 個種子；模擬中斷：0。\n' + '\n'.join(reg) + f'\n- 第 100 代左右差異的方向和背景相反（右區比左區淺）的種子：有屏障 {n0[W]} 個、無屏障 {n0[N]} 個。\n' + '\n'.join(an) + '\n- 屏障開啟時跨區交配減少指數是 NA（不可能跨區交配）；無屏障時，跨區交配太少的世代也是 NA。')
    E.write(notes(E, '地理屏障是否會增加兩個族群的性狀差異？', design, res, over={W: {'wall': '1（第 100 代起 0）'}, N: {'wall': 0}}, files='- `gene_flow.csv`：遷徙、跨區交配與跨區基因流。\n'))
    keep('exp5.主要.gap', R); [keep(f'exp5.次要.{k}', r) for k, r in sec.items()]; keep('exp5.補充.m', Rm); keep('exp5.補充.gap120', R120)
    for (g, k, t), r in rem.items(): keep(f'exp5.移除後.{g}.{k}.{t}', r)
    for k, r in did.items(): keep(f'exp5.移除後.差異中的差異.{k}', r)
    for g, r in iso.items(): keep(f'exp5.生殖隔離.{g}', r, 挑剔度=kk[g])
    for g in (W, N):
        for t in T: keep(f'exp5.平均.{g}.{t}', **{k: describe(E.at(g, t, k)) for k in ('cL', 'cR', 'gap', 'Q', 'nL', 'nR', 'localAdapt', 'crossProp')})
    keep('exp5.基因流', **{f'{g}.{lab}': v for (g, lab), v in flow.items()}); keep('exp5.區域消失', 記錄=reg, 方向相反=n0, 滅絕=ext)
    return E


# ================= 實驗六 =================
def exp6():
    E = Exp('exp6', 'exp6_突變與遺傳變異'); M, Z = '突變率 4%', '突變率 0'; T = [0, 25, 50, 75, 100]; df = E.df
    df['mutPerKid'] = df.mutA / df.mutKids.where(df.mutKids > 0); NAME['mutPerKid'] = '每隻子代的新突變數'
    E.add_summary(['gA', 'gW', 'sdc', 'c', 'D', 'mm', 'n', 'np', 'v', 'mutA', 'mutC', 'mutPerKid'], T)
    R = E.add_comp(f'{M} − {Z}', NAME['gA'], 100, paired(E.at(M, 100, 'gA'), E.at(Z, 100, 'gA')), '主要')
    sec = {k: E.add_comp(f'{M} − {Z}', NAME[k], 100, paired(E.at(M, 100, k), E.at(Z, 100, k)), '次要') for k in ['sdc', 'gW', 'D', 'mm', 'c', 'n']}
    chg = {g: E.add_comp(f'{g}：第100代 − 第0代', NAME['gA'], 100, paired(E.at(g, 100, 'gA'), E.at(g, 0, 'gA')), '補充') for g in (M, Z)}
    mu = {k: describe(E.per_seed(M, k, 0, 99)) for k in ('mutA', 'mutC', 'mutPerKid')}; mz = int(df[df.group == Z][['mutA', 'mutC']].fillna(0).sum().sum()); better = int((E.at(M, 100, 'D') < E.at(Z, 100, 'D')).sum()); write_dists(E, True)
    loss = 1 - E.at(Z, 100, 'gA').mean() / E.at(Z, 0, 'gA').mean()
    fig, ax = new(); E.band(ax, 'gA', dec=2); ax.set_ylim(bottom=0); ax.set_xlabel(XG); ax.set_ylabel('體色等位基因效應值標準差'); E.save(fig, 'exp6_遺傳效應值標準差.png', '有突變時遺傳變異增加，沒有突變時逐代流失', BAND_NOTE + '；兩組都有天敵')
    fig, axs = new(11, 4.8, 1, 3, sharey=True); xs = np.arange(35) * 2 - 30 + 1
    PR = {(g, t): allele_props(E, g, t).mean(0) * 100 for g in (Z, M) for t in (0, 50, 100)}; top = max(v.max() for v in PR.values())
    for ax, t in zip(axs, (0, 50, 100)):
        for g in (Z, M): ax.plot(xs, PR[(g, t)], color=COL[g], lw=2, label=f'{g}（n＝30）')
        ax.set_title(f'第 {t} 代', fontsize=13, loc='left'); ax.set_xlabel('體色等位基因效應值（每 2 一格）'); ax.set_ylim(0, top * 1.08)
    axs[0].set_ylabel('等位基因比例（%）'); axs[0].legend(loc='upper right'); E.save(fig, 'exp6_等位基因效應值分布.png', '沒有突變時分布變窄變尖，有突變時維持寬廣', f'線＝30 個種子的平均比例（每個種子先算自己的比例，沒有誤差線）；超出 −30 到 40 的另記在 allele_distribution.csv；{SEED_NOTE}')
    for key, yl, fn, ttl in [('D', 'D＝|平均體色 − 背景 25|', 'exp6_D.png', '兩組都接近背景，有突變組反而離得稍遠'), ('sdc', '體色表現型標準差', 'exp6_體色表現型標準差.png', '有突變時，個體之間的體色差異比較大'), ('c', '平均體色（0 淺–100 深）', 'exp6_平均體色.png', '兩組的平均體色都往背景 25 移動')]:
        fig, ax = new(); E.band(ax, key, dec=1); ax.set_xlabel(XG); ax.set_ylabel(yl); ref(ax, 25, '背景 25', x=.01, va='top') if key == 'c' else ax.set_ylim(bottom=0); E.save(fig, fn, ttl, BAND_NOTE + '；兩組都有天敵')
    fig, ax = new(); E.band(ax, 'mutC', dec=0, t1=99); ax.set_ylim(bottom=0); ax.set_xlabel(XG); ax.set_ylabel('體色基因座的新突變數（個／代）'); E.save(fig, 'exp6_新突變數.png', '每代的新突變數隨族群大小變動', BAND_NOTE + '；每隻子代有 12 個體色等位基因')
    fig, axs = new(12, 5.6, 1, 2)
    for ax, k, yl, r in zip(axs, ('gA', 'D'), ('體色等位基因效應值標準差（第 100 代）', 'D＝|平均體色 − 背景 25|（第 100 代）'), (R, sec['D'])): paired_panel(ax, E.at(M, 100, k), E.at(Z, 100, k), M, Z, yl, r, k); ax.set_title(stat_sub(r, k), fontsize=11, color=INK2, loc='left')
    E.save(fig, 'exp6_配對比較_第100代.png', '突變增加遺傳變異，但沒有讓平均體色更接近背景', PAIR_NOTE)
    ext, an = anomalies(E, ['gA', 'c', 'D'])
    design = ('突變率 0 對突變率 4%（預設），其他用預設值，包括 5 隻天敵、背景 25、起始平均體色 50。\n\n「突變率 4%」組和實驗二的「有天敵」組設定與種子完全相同，是同一批模擬。')
    res = (f'## 主要結果（第 100 代）\n\n- 體色等位基因效應值標準差：{line(R, "gA")}。\n\n## 次要結果（第 100 代）\n\n' + '\n'.join(f'- {NAME[k]}：{line(r, k)}。' for k, r in sec.items()) +
           f'\n- 第 100 代平均體色比較接近背景（D 較小）的種子：突變率 4% 組 {better} 個、突變率 0 組 {30-better} 個。\n- 新突變事件（突變率 4% 組，第 0–99 代平均）：每代全部等位基因 {mu["mutA"]["mean"]:.0f} 個（95% 信賴區間 {mu["mutA"]["lo"]:.0f}–{mu["mutA"]["hi"]:.0f}），其中體色基因座 {mu["mutC"]["mean"]:.0f} 個（{mu["mutC"]["lo"]:.0f}–{mu["mutC"]["hi"]:.0f}）；每隻子代平均 {mu["mutPerKid"]["mean"]:.2f} 個。突變率 0 組合計 {mz} 個。\n\n'
           '## 補充：各組自己和起始族群相比\n\n' + '\n'.join(f'- {g}，{NAME["gA"]}：{line(r, "gA")}。' for g, r in chg.items()) + f'\n- 突變率 0 組第 100 代比起始少了 {loss*100:.0f}%。\n\n'
           '## 解讀時要注意\n\n- 族群數量的差異不能直接說是體色造成的：有突變時速度也演化得比較快（第 100 代平均速度 ' + f'{E.at(M, 100, "v").mean():.2f} 對 {E.at(Z, 100, "v").mean():.2f}），每隻蟲需要更多食物，族群會變小；天敵數量也不同（{E.at(M, 100, "np").mean():.1f} 對 {E.at(Z, 100, "np").mean():.1f} 隻）。\n'
           '- 起始族群本來就有很多體色變異，環境又固定不變，所以沒有突變也能適應。這不代表突變沒有用：環境改變或時間更長時，沒有新變異可能反而不利。這次沒有測試。\n\n'
           f'## 異常紀錄\n\n- 族群滅絕：{ext} 個種子；模擬中斷：0。\n' + '\n'.join(an))
    E.write(notes(E, '突變是否會增加族群的遺傳變異？突變是否必然使族群更適應環境？', design, res, files='- `allele_distribution.csv`：指定世代每個種子的體色等位基因效應值分布（每 2 一格）。\n'))
    keep('exp6.主要.gA', R); [keep(f'exp6.次要.{k}', r) for k, r in sec.items()]; [keep(f'exp6.補充.gA變化.{g}', r) for g, r in chg.items()]; keep('exp6.突變數', **mu, 突變率0合計=mz, 較接近背景的種子數=better, 流失比例=loss, 滅絕=ext)
    for g in (M, Z):
        for t in T: keep(f'exp6.平均.{g}.{t}', **{k: describe(E.at(g, t, k)) for k in ('gA', 'sdc', 'c', 'D', 'mm', 'n', 'np', 'v')})
    return E


if __name__ == '__main__':
    for f in (exp1, exp2, exp4, exp5, exp6):
        E = f(); print(E.J['name'], '完成：', len(E.charts), '張圖、', len(E.comp), '項比較')
    clean = lambda o: {k: clean(v) for k, v in o.items()} if isinstance(o, dict) else [clean(v) for v in o] if isinstance(o, list) else (None if isinstance(o, float) and not np.isfinite(o) else o.item() if isinstance(o, np.generic) else o)
    with open(os.path.join(BASE, 'results.json'), 'w', encoding='utf8') as fh:
        json.dump(clean(RES), fh, ensure_ascii=False, indent=1)
