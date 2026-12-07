"""Site-level statistical analysis of coral bleaching."""
from pathlib import Path
import argparse
import json
import hashlib
import platform
import scipy
from itertools import combinations
import numpy as np
import pandas as pd
from scipy import stats

GROUPS = ['Malaysia', 'Other Southeast Asia', 'Rest of world excluding Southeast Asia']
EXPOSURES = ['Sheltered', 'Exposed', 'Sometimes']
PREDICTORS = ['SSTA_DHW', 'Turbidity']
OUTCOME = 'Percent_Bleaching_mean'
RESTRICTED = 'reef_check_window_bleaching_mean'


class PortableRNG:
    """Reproducible 32-bit LCG for matching reference bootstrap draws."""
    def __init__(self, seed):
        self.state = int(seed) & 0xffffffff
        self.cache = {}

    def integers(self, high, size):
        if not 0 < high < 2**21 or size < 1:
            raise ValueError('Unsupported draw size/range')
        if size not in self.cache:
            powers = np.multiply.accumulate(np.full(size, 1664525, dtype=np.uint32), dtype=np.uint32)
            previous = np.concatenate((np.ones(1, dtype=np.uint32), powers[:-1]))
            offsets = np.cumsum(previous, dtype=np.uint32) * np.uint32(1013904223)
            self.cache[size] = powers, offsets
        powers, offsets = self.cache[size]
        states = powers * np.uint32(self.state) + offsets
        self.state = int(states[-1])
        return ((states.astype(np.uint64) * np.uint64(high)) >> 32).astype(np.intp)

    def choice(self, a, size, replace=True):
        if not replace:
            raise ValueError('Only sampling with replacement is supported')
        return a[self.integers(len(a), size)]


class WeightedSpearman:
    """Midranks recomputed for each bootstrap sample using integer frequencies."""
    def __init__(self, a):
        self.n = len(a)
        self.x = np.unique(a[:, 0], return_inverse=True)[1].reshape(-1)
        self.y = np.unique(a[:, 1], return_inverse=True)[1].reshape(-1)
        self.nx = int(self.x.max()) + 1 if self.n else 0
        self.ny = int(self.y.max()) + 1 if self.n else 0

    def __call__(self, w):
        n = w.sum()
        if n < 2:
            return np.nan
        def ranks(idx, k):
            counts = np.bincount(idx, weights=w, minlength=k)
            return (np.cumsum(counts) - (counts - 1) / 2)[idx] - (n + 1) / 2
        x, y = ranks(self.x, self.nx), ranks(self.y, self.ny)
        vx, vy = np.sum(w*x*x), np.sum(w*y*y)
        if vx == 0 or vy == 0:
            return np.nan
        return float(np.sum(w*x*y) / np.sqrt(vx*vy))



def interval(values, alpha=.05):
    a = np.asarray(values, dtype=float)
    a = a[np.isfinite(a)]
    if len(a) < 2:
        raise ValueError('Insufficient valid bootstrap replicates')
    return dict(ci=np.quantile(a, [alpha/2, 1-alpha/2]).tolist(), valid=int(len(a)))


def holm(p):
    p = np.asarray(p, dtype=float)
    order = np.argsort(p)
    adj = np.empty_like(p)
    adj[order] = np.minimum(1, np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)))
    return adj


def mw(a, b):
    u, p = stats.mannwhitneyu(a, b, alternative='two-sided', method='asymptotic')
    return dict(U=float(u), p=float(p), rank_biserial=float(2*u/(len(a)*len(b))-1),
                mean_diff=float(np.mean(a)-np.mean(b)))


def bootstrap_mean(a, b, rng, B):
    draws = [rng.choice(a, len(a), replace=True).mean() -
             rng.choice(b, len(b), replace=True).mean() for _ in range(B)]
    return interval(draws)


def group_test(groups, labels, rng, B):
    h, p = stats.kruskal(*groups)
    pooled = np.concatenate(groups)
    n = len(pooled)
    ranks = stats.rankdata(pooled, method='average')
    sizes = np.array([len(a) for a in groups])
    avg_ranks = [v.mean() for v in np.split(ranks, np.cumsum(sizes)[:-1])]
    counts = np.unique(pooled, return_counts=True)[1].astype(float)
    var_rank = n*(n+1)/12 - np.sum(counts**3-counts)/(12*(n-1))
    result = dict(H=float(h), df=len(groups)-1, p=float(p), rank_epsilon_squared=float(h/(n-1)),
                  n=int(n), posthoc=[])
    # Dunn post-hoc only after a significant omnibus test.
    if p < .05:
        for i,j in combinations(range(len(groups)), 2):
            a,b = groups[i],groups[j]
            z = (avg_ranks[i]-avg_ranks[j])/np.sqrt(var_rank*(1/len(a)+1/len(b)))
            result['posthoc'].append(dict(first=labels[i], second=labels[j], z=float(z),
                p=float(2*stats.norm.sf(abs(z))), rank_biserial=mw(a,b)['rank_biserial'],
                mean_diff=float(a.mean()-b.mean()), mean_diff_CI95=bootstrap_mean(a,b,rng,B)))
        for row, adj in zip(result['posthoc'], holm([x['p'] for x in result['posthoc']])):
            row['p_holm']=float(adj)
    return result


def pairs(frame, predictor):
    return frame[[f'full_{predictor}_mean', f'full_{predictor}_paired_bleaching_mean']].dropna().to_numpy(float)


def rho(a):
    if len(a)<2 or np.ptp(a[:,0])==0 or np.ptp(a[:,1])==0:
        return np.nan
    return float(stats.spearmanr(a[:,0], a[:,1]).statistic)


def bootstrap_rho(a, rng, B):
    f = WeightedSpearman(a)
    return np.array([f(np.bincount(rng.integers(len(a), size=len(a)), minlength=len(a))) for _ in range(B)])


def diagnostics(groups, labels):
    rows=[]
    for label,a in zip(labels,groups):
        jb=stats.jarque_bera(a)
        rows.append(dict(group=label,n=len(a),mean=float(a.mean()),median=float(np.median(a)),
            sd=float(a.std(ddof=1)),skew=float(stats.skew(a)),zero=int(np.sum(a==0)),
            JB=float(jb.statistic),JB_p=float(jb.pvalue)))
    bf=stats.levene(*groups,center='median')
    return dict(groups=rows,brown_forsythe=dict(F=float(bf.statistic),p=float(bf.pvalue)))


def spatial_sensitivity(sites,samples,exposure_by_site,rng,B,block_deg=1):
    # Jointly resample occupied coordinate cells, including cross-region cells.
    coords=samples[['Site_ID','Latitude_Degrees','Longitude_Degrees']].drop_duplicates()
    assert not coords.isna().any().any() and coords.Site_ID.is_unique, 'Coordinates require review'
    s=sites.merge(coords,on='Site_ID',validate='one_to_one')
    assert len(s)==len(sites)
    cells=np.floor(s[['Latitude_Degrees','Longitude_Degrees']].to_numpy()/block_deg).astype(int)
    # Number occupied cells in the order they first appear in the source CSV.
    _, first, inverse=np.unique(cells,axis=0,return_index=True,return_inverse=True)
    remap=np.empty(len(first),dtype=int); remap[np.argsort(first)]=np.arange(len(first))
    block=remap[inverse.reshape(-1)]
    K=int(block.max()+1)
    groups=[s.exclusive_group.eq(g).to_numpy() for g in GROUPS]
    full=s[OUTCOME].to_numpy(float); restricted=s[RESTRICTED].to_numpy(float)
    p_arrays={p:s[[f'full_{p}_mean',f'full_{p}_paired_bleaching_mean']].to_numpy(float) for p in PREDICTORS}
    rc_arrays={p:s[[f'reef_check_window_{p}_mean',f'reef_check_window_{p}_paired_bleaching_mean']].to_numpy(float) for p in PREDICTORS}
    e=s.Site_ID.map(exposure_by_site)
    emasks=[e.eq(k).to_numpy() for k in EXPOSURES]
    def setup(a, masks):
        result=[]
        for g in masks:
            valid=g & np.isfinite(a).all(axis=1)
            result.append((valid, WeightedSpearman(a[valid])))
        return result
    p_specs={p:setup(a,groups) for p,a in p_arrays.items()}
    rc_specs={p:setup(a,[groups[0],~groups[0]]) for p,a in rc_arrays.items()}
    # Shared multiplicity for all sites in a sampled cell.
    def wmean(a,w,mask):
        valid=mask & np.isfinite(a)
        den=w[valid].sum()
        return np.sum(a[valid]*w[valid])/den if den else np.nan
    means=[]; diffs=[]; rc_diffs=[]
    for _ in range(B):
        counts=np.bincount(rng.integers(K,size=K),minlength=K); w=counts[block]
        m=[wmean(full,w,g) for g in groups]
        em=[wmean(full,w,g) for g in emasks]
        means.append([m[0]-m[1],m[0]-m[2],wmean(restricted,w,groups[0])-wmean(restricted,w,~groups[0]),em[1]-em[0],em[2]-em[0]])
        d=[]
        for p in PREDICTORS:
            vals=[f(w[valid]) for valid,f in p_specs[p]]
            d.extend([vals[0]-vals[1],vals[0]-vals[2]])
        diffs.append(d)
        rcd=[]
        for p in PREDICTORS:
            vals=[f(w[valid]) for valid,f in rc_specs[p]]
            rcd.append(vals[0]-vals[1])
        rc_diffs.append(rcd)
    return dict(block_degrees=block_deg,occupied_blocks=K,blocks_by_group=[int(len(np.unique(block[g]))) for g in groups],
        mean_comparison_order=['MY minus Other SEA','MY minus Outside SEA','Restricted MY minus non-MY','Exposed minus Sheltered','Sometimes minus Sheltered'],
        mean_diff_CI95=[interval(a) for a in np.array(means).T],
        correlation_comparison_order=[f'{p}: MY minus {g}' for p in PREDICTORS for g in GROUPS[1:]],
        correlation_diff_CI98_75=[interval(a,.05/4) for a in np.array(diffs).T],
        restricted_correlation_order=PREDICTORS,
        restricted_correlation_diff_CI97_5=[interval(a,.05/2) for a in np.array(rc_diffs).T])


def blob_sha(path):
    data=path.read_bytes()
    return hashlib.sha1(f"blob {len(data)}\0".encode()+data).hexdigest()

def main(root, B, spatial_B, block_sizes=(0.5,1,2)):
    rng=PortableRNG(4033)
    data=root/'data'/'processed'
    sites=pd.read_csv(data/'bleaching_sites.csv',float_precision='round_trip'); my=pd.read_csv(data/'malaysia_samples.csv',float_precision='round_trip')
    assert sites.Site_ID.is_unique and my.Sample_ID.is_unique
    assert set(sites.exclusive_group)==set(GROUPS)
    assert sites[OUTCOME].between(0,100).all()
    frames=[sites[sites.exclusive_group.eq(g)] for g in GROUPS]
    geo=[f[OUTCOME].to_numpy(float) for f in frames]
    assert my.Exposure.notna().all() and my.groupby('Site_ID').Exposure.nunique().eq(1).all()
    e=my.groupby('Site_ID').agg(exposure=('Exposure','first'),bleaching=('Percent_Bleaching','mean'))
    assert set(e.exposure)==set(EXPOSURES) and set(e.index)==set(frames[0].Site_ID)
    # Canonical site means, checked against the sample export.
    exp=[frames[0].loc[frames[0].Site_ID.map(e.exposure).eq(k),OUTCOME].to_numpy(float) for k in EXPOSURES]
    rc=[f[RESTRICTED].dropna().to_numpy(float) for f in [frames[0],sites[~sites.exclusive_group.eq('Malaysia')]]]
    assert np.allclose(e.bleaching.sort_index(), frames[0].set_index('Site_ID')[OUTCOME].sort_index())
    out=dict(input_git_blob_sha={name:blob_sha(data/name) for name in ['bleaching_sites.csv','malaysia_samples.csv','bleaching_samples.csv']},
        versions=dict(python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__),
        seed=4033,spatial_seed=904033,random_generator='portable LCG32 (1664525, 1013904223)',site_bootstrap_replicates=B,spatial_bootstrap_replicates=spatial_B,
        assumptions=dict(geography=diagnostics(geo,GROUPS),restricted=diagnostics(rc,['MY','non-MY']),exposure=diagnostics(exp,EXPOSURES)),
        RQ1=group_test(geo,GROUPS,rng,B),RQ3=group_test(exp,EXPOSURES,rng,B))
    # Descriptive intervals only; preserve the reference resampling order.
    if not out['RQ3']['posthoc']:
        out['RQ3']['exploratory_mean_intervals']=[dict(first=EXPOSURES[i],second=EXPOSURES[j],
            mean_diff=float(exp[i].mean()-exp[j].mean()),CI95=bootstrap_mean(exp[i],exp[j],rng,B))
            for i,j in combinations(range(3),2)]
    # Direct pairwise ranks, separate from Dunn’s pooled ranks.
    direct=[dict(first=GROUPS[i],second=GROUPS[j],**mw(geo[i],geo[j])) for i,j in combinations(range(3),2)]
    for row,adj in zip(direct,holm([x['p'] for x in direct])): row['p_holm']=float(adj)
    out['RQ1_direct_pairwise_sensitivity']=direct
    out['RQ1_sensitivity']={}
    for label,(a,b) in [('all_surveys',(geo[0],np.concatenate(geo[1:]))),('reef_check_2003_2019',rc)]:
        out['RQ1_sensitivity'][label]=dict(**mw(a,b),mean_diff_CI95=bootstrap_mean(a,b,rng,B))
    out['RQ2']={}
    for p in PREDICTORS:
        a=[pairs(f,p) for f in frames]; observed=[rho(x) for x in a]; boot=[bootstrap_rho(x,rng,B) for x in a]
        out['RQ2'][p]=dict(within=[dict(group=g,n=len(x),rho=r,CI95=interval(b),CI99_1667=interval(b,.05/6))
            for g,x,r,b in zip(GROUPS,a,observed,boot)],
            between=[dict(first=GROUPS[0],second=GROUPS[j],delta=observed[0]-observed[j],
                CI95=interval(boot[0]-boot[j]),CI98_75=interval(boot[0]-boot[j],.05/4)) for j in [1,2]])
    out['RQ2_restricted']={}
    for p in PREDICTORS:
        a=[f[[f'reef_check_window_{p}_mean', f'reef_check_window_{p}_paired_bleaching_mean']].dropna().to_numpy(float) for f in [frames[0],sites[~sites.exclusive_group.eq('Malaysia')]]]
        observed=[rho(x) for x in a]
        out['RQ2_restricted'][p]=dict(n=[len(x) for x in a],rho=observed,delta=observed[0]-observed[1])
    if spatial_B:
        samples=pd.read_csv(data/'bleaching_samples.csv',usecols=['Site_ID','Latitude_Degrees','Longitude_Degrees'],float_precision='round_trip')
        out['spatial_sensitivity']=[spatial_sensitivity(sites,samples,e.exposure,PortableRNG(904033),spatial_B,deg) for deg in block_sizes]
    dest=root/'outputs'/'statistical'/'results.json'; dest.parent.mkdir(parents=True,exist_ok=True)
    dest.write_text(json.dumps(out,indent=2,allow_nan=False),encoding='utf-8')
    print(f'Saved {dest}')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path.cwd())
    parser.add_argument('--bootstrap',type=int,default=5000)
    parser.add_argument('--spatial-bootstrap',type=int,default=5000)
    parser.add_argument('--block-degrees',type=float,nargs='+',default=[0.5,1,2])
    args=parser.parse_args()
    if args.bootstrap<2 or args.spatial_bootstrap<0 or args.spatial_bootstrap==1:
        parser.error('Use at least 2 bootstrap replicates, or 0 to skip spatial sensitivity')
    if any(x<=0 for x in args.block_degrees): parser.error('Block sizes must be positive')
    main(args.root,args.bootstrap,args.spatial_bootstrap,args.block_degrees)
