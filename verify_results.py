"""Verify results against independent calculations."""
import json
from pathlib import Path
import numpy as np

def check(actual, expected, name, rtol=1e-6, atol=1e-10):
    if not np.allclose(actual,expected,rtol=rtol,atol=atol):
        raise AssertionError(f'{name}: {actual} != {expected}')

def main():
    folder=Path(__file__).resolve().parent/'outputs'/'statistical'
    a=json.loads((folder/'results.json').read_text()); e=json.loads((folder/'independent_verification.json').read_text())
    if a['input_git_blob_sha']!=e['git_blob_sha']:
        raise SystemExit('Input file hashes differ: check CSV version or line-ending conversion before comparison.')
    for key in ['RQ1','RQ3']:
        for stat in ['H','p','rank_epsilon_squared']:check(a[key][stat],e[key][stat],f'{key} {stat}',atol=0)
    check([x['z'] for x in a['RQ1']['posthoc']],e['RQ1']['dunn_z'],'Dunn z')
    check([x['p_holm'] for x in a['RQ1']['posthoc']],e['RQ1']['dunn_holm'],'Dunn Holm p',atol=0)
    check([x['p'] for x in a['RQ1_direct_pairwise_sensitivity']],e['RQ1']['direct_mw_p_unadjusted'],'Direct MW p',atol=0)
    for name,ref in [('all_surveys','RQ1_pooled'),('reef_check_2003_2019','RQ1_restricted')]:
        for stat in ['U','p']:check(a['RQ1_sensitivity'][name][stat],e[ref][stat],name+' '+stat,atol=0)
    for predictor,alias in [('SSTA_DHW','heat'),('Turbidity','turbidity')]:
        check([x['rho'] for x in a['RQ2'][predictor]['within']],e['RQ2']['rho_'+alias],predictor+' rho')
        check(a['RQ2_restricted'][predictor]['rho'],e['RQ2_restricted']['rho_'+alias],predictor+' restricted rho')
    check([x['rank_biserial'] for x in a['RQ1']['posthoc']],e['RQ1']['pair_rank_biserial'],'Dunn accompanying pairwise effects')
    check([x['mean_diff'] for x in a['RQ1']['posthoc']],e['RQ1']['mean_differences'],'Geography mean differences')
    for name,ref in [('all_surveys','RQ1_pooled'),('reef_check_2003_2019','RQ1_restricted')]:
        check(a['RQ1_sensitivity'][name]['rank_biserial'],e[ref]['rbc'],name+' rank-biserial')
        check(a['RQ1_sensitivity'][name]['mean_diff'],e[ref]['mean_difference'],name+' mean difference')
    for key in ['geography','restricted','exposure']:
        check(a['assumptions'][key]['brown_forsythe']['F'],e['diagnostics'][key+'_BF_F'],key+' Brown-Forsythe F')
    check([x['JB'] for x in a['assumptions']['geography']['groups']],e['diagnostics']['geography_JB'],'Jarque-Bera')
    check([x['n'] for x in a['assumptions']['exposure']['groups']],e['RQ3']['site_counts'],'Exposure counts')
    check([x['mean'] for x in a['assumptions']['exposure']['groups']],e['RQ3']['means'],'Exposure means')
    check([x['median'] for x in a['assumptions']['exposure']['groups']],e['RQ3']['medians'],'Exposure medians')
    check([x['sd'] for x in a['assumptions']['exposure']['groups']],e['RQ3']['sds'],'Exposure SDs')
    if a['RQ3']['posthoc']: raise AssertionError('RQ3 formal post-hoc tests must not be reported')
    print('PASS: input hashes, diagnostics, rank tests, correlations and effect sizes.')
    if a['site_bootstrap_replicates']!=5000 or a['spatial_bootstrap_replicates']!=5000:
        raise SystemExit('Run the full 5,000-replicate configuration before verifying report intervals.')
    for i,(predictor,alias) in enumerate([('SSTA_DHW','heat'),('Turbidity','turbidity')]):
        check([x['CI98_75']['ci'] for x in a['RQ2'][predictor]['between']],e['RQ2']['site_CI98_75'][2*i:2*i+2],predictor+' adjusted site intervals',atol=2e-6)
        check([x['CI99_1667']['ci'] for x in a['RQ2'][predictor]['within']],e['RQ2']['within_CI99_1667'][alias],predictor+' adjusted within-region intervals',atol=2e-6)
    check([x['mean_diff_CI95']['ci'] for x in a['RQ1']['posthoc']],e['site_mean_CI95']['geography'],'Geographical mean intervals',atol=2e-6)
    check([a['RQ1_sensitivity'][key]['mean_diff_CI95']['ci'] for key in ['all_surveys','reef_check_2003_2019']],e['site_mean_CI95']['pooled_and_restricted'],'Pooled and restricted mean intervals',atol=2e-6)
    expected={r['size']:r for r in e['spatial']}
    actual={r['block_degrees']:r for r in a.get('spatial_sensitivity',[])}
    if set(actual)!=set(expected): raise AssertionError('Use all three block sizes: 0.5, 1, 2 degrees')
    for size,row in actual.items():
        ref=expected[size]
        check(row['occupied_blocks'],ref['blocks'],f'{size} occupied blocks',atol=0)
        check(row['blocks_by_group'],ref['group_blocks'],f'{size} regional blocks',atol=0)
        for ak,ek in [('correlation_diff_CI98_75','full_corr_CI98_75'),('restricted_correlation_diff_CI97_5','restricted_corr_CI97_5'),('mean_diff_CI95','mean_CI95')]:
            check([x['ci'] for x in row[ak]],ref[ek],f'{size} degrees {ak}',atol=2e-6)
        print(f'PASS: {size} degree spatial-block intervals.')
    print('PASS: all report bootstrap intervals.')
if __name__=='__main__':main()
