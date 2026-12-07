"""Numerical and synthetic-data tests."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from scipy import stats
from statistical_analysis import GROUPS, EXPOSURES, PREDICTORS, OUTCOME, RESTRICTED, main, mw, holm, group_test, rho, PortableRNG, WeightedSpearman


def run():
    # RNG parity across batches.
    seed=4033
    rng_portable=PortableRNG(seed)
    for high,size in [(594,594),(1238,1238),(47,47),(663,663),(10,1),(10,5)]:
        expected=[]
        for _ in range(size):
            seed=(1664525*seed+1013904223) & 0xffffffff
            expected.append((seed*high)>>32)
        assert np.array_equal(rng_portable.integers(high,size),expected)
        assert rng_portable.state==seed
    # Weighted-rank parity with SciPy.
    a_ties=np.array([[0.,1.],[0.,2.],[1.,1.],[2.,4.],[5.,3.]])
    f=WeightedSpearman(a_ties)
    for w in [np.array([1,1,1,1,1]),np.array([3,0,1,2,4]),np.array([0,0,0,2,1]),np.array([0,0,0,2,0])]:
        assert np.allclose(f(w),rho(np.repeat(a_ties,w,axis=0)),equal_nan=True)
    a=np.array([0.,2.,5.]); b=np.array([3.,6.,8.]); c=np.array([10.,15.,20.])
    assert np.isclose(stats.kruskal(a,b,c).statistic,6.488888888888889)
    assert np.isclose(mw(a,b)['rank_biserial'],-7/9)
    assert np.isclose(rho(np.array([[1,0],[2,2],[3,10],[4,5],[5,20]],float)),.9)
    assert np.allclose(holm([.01,.04,.03]),[.03,.06,.06])
    rng=np.random.default_rng(77)
    g=group_test([a,b,c],GROUPS,rng,20)
    assert np.isclose(g['H'],6.488888888888889) and len(g['posthoc'])==3
    # Synthetic dataset: 18 sites per group, two visits per site.
    with TemporaryDirectory() as td:
        root=Path(td); d=root/'data'/'processed'; d.mkdir(parents=True)
        sites=[]; samples=[]; my=[]
        for i,group in enumerate(GROUPS):
            for j in range(18):
                k=18*i+j+1; y=float((j+2*i)%13+i*5); exposure=EXPOSURES[j%3]
                row={'Site_ID':k,'exclusive_group':group,OUTCOME:y,RESTRICTED:y}
                for p in PREDICTORS:
                    for pre in ['full','reef_check_window']:
                        row[f'{pre}_{p}_mean']=float(j+1 if p=='SSTA_DHW' else (j%5)+1)
                        row[f'{pre}_{p}_paired_bleaching_mean']=y
                sites.append(row)
                for visit in range(2):
                    rec={'Site_ID':k,'Sample_ID':2*k+visit,'Latitude_Degrees':i*25+j*2+.1,'Longitude_Degrees':j*2+.2,'Exposure':exposure,'Percent_Bleaching':y}
                    samples.append(rec)
                    if i==0:my.append(rec)
        pd.DataFrame(sites).to_csv(d/'bleaching_sites.csv',index=False)
        pd.DataFrame(samples).to_csv(d/'bleaching_samples.csv',index=False)
        pd.DataFrame(my).to_csv(d/'malaysia_samples.csv',index=False)
        main(root,40,40,(.5,1,2))
        out=json.loads((root/'outputs/statistical/results.json').read_text())
        assert out['RQ1']['n']==54 and out['RQ3']['n']==18
        assert len(out['spatial_sensitivity'])==3 and len(out['RQ2_restricted'])==2
    print('PASS: numerical and synthetic-data tests.')

if __name__=='__main__':run()
