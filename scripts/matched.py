"""Small-sample, complete-pair summaries for stacked tissue sections."""
from itertools import combinations, permutations, product
from math import factorial
import numpy as np
import pandas as pd
from scipy.stats import rankdata

KEY = ["group", "section_um", "donor"]
METRICS = ["depth_um", "intensity_DN"]
MAX_EXACT = 100000

def sign_flip(delta):
    """Two-sided test of the mean. Large enumerations are left untested."""
    n = len(delta)
    if n < 2 or 2**n > MAX_EXACT:
        return np.nan
    x = np.asarray(delta, float)
    target = abs(x.sum())
    values = np.asarray(list(product((-1, 1), repeat=n))) @ x
    return np.mean(np.abs(values) >= target - max(1, target)*1e-12)

def friedman(wide):
    """Exact conditional rank test, including tied ranks and a bounded runtime."""
    a = wide.dropna()
    n, k = a.shape
    if n < 2 or k < 3 or k > 8 or n > 16 or factorial(k)**n > MAX_EXACT:
        return {"n": n, "Q": np.nan, "W": np.nan, "p": np.nan}
    r = rankdata(a.to_numpy(), axis=1) - (k+1)/2
    total = (r*r).sum()
    observed = (r.sum(0)**2).sum()
    q = (k-1)*observed/total if total else 0
    null = np.array(list(product(*(permutations(row) for row in r))))
    p = np.mean((null.sum(axis=1)**2).sum(axis=1) >= observed-1e-10)
    return dict(n=n, Q=q, W=q/(n*(k-1)), p=p)

def holm(rows):
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    # Reserve one slot for each planned but untestable hypothesis.
    p = df.p.fillna(1).to_numpy()
    idx = np.argsort(p)
    adj = np.empty(len(p))
    adj[idx] = np.minimum(1, np.maximum.accumulate(p[idx]*np.arange(len(p),0,-1)))
    df["p_holm"] = np.where(df.p.isna(), np.nan, adj)
    return df

def comparisons(wide, context, pairs, omnibus, differences, interactions):
    if wide.shape[1] >= 3:
        omnibus.append(dict(**context, **friedman(wide)))
    for a,b in combinations(wide.columns, 2):
        subset = wide[[a,b]].dropna()
        delta = subset[b]-subset[a]
        meta = dict(**context, reference=a, comparison=b)
        pairs.append(dict(**meta, n=len(delta), mean_reference=subset[a].mean(),
                          mean_comparison=subset[b].mean(), delta=delta.mean(),
                          SD=delta.std(), median=delta.median(), p=sign_flip(delta)))
        for donor,d in delta.items():
            differences.append(dict(**meta, donor=donor, delta=d,
                                    mean_without=delta.drop(donor).mean()))
        if context["axis"] == "group":
            interactions.setdefault((context["metric"],a,b), {})[context["fixed"]] = delta

def summarize(scans):
    """Average repeated sections per donor before any comparison."""
    grouped = scans.groupby(KEY, sort=True)
    means = grouped[METRICS].mean()
    for col in METRICS:
        means["n_"+col] = grouped[col].count()
    means["n_scans"] = grouped.size()
    means = means.reset_index()
    results = {"donors": means}
    conditions, pairs, overall, differences, interactions = [], [], [], [], {}
    for q in METRICS:
        for (g,t), block in means.groupby(KEY[:2]):
            x = block[q].dropna()
            conditions.append(dict(group=g, section_um=t, metric=q, n=len(x), mean=x.mean(),
                                   SD=x.std(), median=x.median(), minimum=x.min(), maximum=x.max(),
                                   CV_pct=100*x.std()/x.mean() if len(x) and x.mean()>0 else np.nan))
        for axis,fixed in (("group","section_um"),("section_um","group")):
            for val, sub in means.groupby(fixed):
                w = sub.pivot(index="donor",columns=axis,values=q)
                w = w.reindex(sorted(w.columns,reverse=axis=="section_um"),axis=1)
                comparisons(w,dict(axis=axis,fixed=val,metric=q),pairs,overall,differences,interactions)
    extra=[]
    for (q,a,b), changes in interactions.items():
        for t,u in combinations(sorted(changes,reverse=True),2):
            d=(changes[u]-changes[t]).dropna()
            extra.append(dict(metric=q,reference=a,comparison=b,from_um=t,to_um=u,
                              n=len(d),delta_of_deltas=d.mean(),SD=d.std(),p=sign_flip(d)))
    # Compare donors across common conditions descriptively, without pseudo-replicating them.
    same = means.pivot(index=KEY[:2],columns="donor",values=METRICS).dropna()
    if not same.empty:
        rows=[]
        for metric in METRICS:
            for code,values in same[metric].items():
                rows.append(dict(metric=metric,donor=code,common_conditions=len(values),
                                 mean=values.mean(),median=values.median(),
                                 highest_including_ties=int((values==same[metric].max(axis=1)).sum())))
        results["common_donors"]=pd.DataFrame(rows)
    results.update(conditions=pd.DataFrame(conditions),paired=holm(pairs),omnibus=holm(overall),
                   individual=pd.DataFrame(differences),interaction=holm(extra))
    return {k:v for k,v in results.items() if not v.empty}
