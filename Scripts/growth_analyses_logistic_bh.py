#!/usr/bin/env python3
"""Reproduce Ontario HA139/155 pairwise weekly binomial GLMs with BH FDR.
Usage: python ha139_155_growth_bh.py ontario_ha_constellations.csv results.csv
Dependencies: pandas, numpy, statsmodels.
The BH family is all estimable unordered pairwise comparisons WITHIN each season.
A pair is estimable when each constellation has >=5 sequences in that season.
"""
import sys
import numpy as np
import pandas as pd
import statsmodels.api as sm
from itertools import combinations
from statsmodels.stats.multitest import multipletests

INPUT = sys.argv[1] if len(sys.argv)>1 else 'ontario_ha_constellations.csv'
OUTPUT = sys.argv[2] if len(sys.argv)>2 else 'ha139_155_growth_BH_results.csv'
df = pd.read_csv(INPUT)
required = {'id','date','season','HA139','HA155'}
assert required.issubset(df.columns), f'Missing columns: {required-set(df.columns)}'
df['date'] = pd.to_datetime(df['date'], errors='raise')
assert df['id'].is_unique, 'Duplicate sequence identifiers: review before analysis'
df['group'] = df['HA139'].astype(str) + '/' + df['HA155'].astype(str)
df['week'] = df['date'].dt.to_period('W-SUN').dt.start_time
expected = {'D/G','D/E','N/G','N/E'}
assert set(df.group).issubset(expected), 'Unexpected constellation: check input'
results = []
for season in ['2025/26','2026/27']:
    data = df.loc[df.season == season]
    for target, reference in combinations(['D/G','D/E','N/G','N/E'],2):
        pair = data.loc[data.group.isin([target,reference])]
        n_target = int((pair.group==target).sum())
        n_ref = int((pair.group==reference).sum())
        if min(n_target,n_ref) < 5:
            continue
        weekly = (pair.groupby(['week','group']).size().unstack(fill_value=0)
                  .reindex(columns=[target,reference],fill_value=0).sort_index())
        t = (weekly.index - weekly.index.min()).days.to_numpy()/7.0
        counts = weekly[[target,reference]].to_numpy()
        model = sm.GLM(counts,sm.add_constant(t),family=sm.families.Binomial()).fit()
        beta, se, p = float(model.params[1]),float(model.bse[1]),float(model.pvalues[1])
        results.append(dict(season=season,target=target,reference=reference,
            n_target=n_target,n_reference=n_ref,weeks=len(weekly),
            OR=np.exp(beta),lower=np.exp(beta-1.96*se),upper=np.exp(beta+1.96*se),p=p))
for season in ['2025/26','2026/27']:
    idx = [i for i,r in enumerate(results) if r['season']==season]
    if idx:
        q = multipletests([results[i]['p'] for i in idx],method='fdr_bh')[1]
        for i,adj in zip(idx,q): results[i]['p_BH']=float(adj)
result = pd.DataFrame(results)
result.to_csv(OUTPUT,index=False,float_format='%.12g')
print(result.to_string(index=False,float_format=lambda x:f'{x:.6g}'))
print('BH family: all estimable pairwise contrasts within each season (min 5 per group).')
print('NOTE: Unadjusted Wald CIs are retained; BH adjusts p-values only.')
