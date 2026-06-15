"""
B2 (AD Workbench server version) — GNPC plasma Cox CDR-worsening, 30 aptamer x 3 scope.

Run on AD Workbench from the project root (containing ./data and ./results) after running
3.Linear_mixed_model_baseline_dx_time_interaction.R (which writes
./results/lmm_signature_30.csv). Uses ONLY the outputs of scripts 1-2 (the data/
folder) plus the discovery signature.

Model : prot_z + bl_age + sex + bl_cdr_cat + site + PC1..PC5 (one-hot drop_first)
        PC1-5 = baseline-visit plasma proteomic PCs (row-aligned PCA file)
FDR   : per-scope BH across 30 aptamer
Cited : CN+MCI scope, PC-adjusted, no education (consistency with discovery LMM)
Output: ./results/B2_gnpc_cox_cdr_worsening_30aptamer.csv               (MAIN)
        ./results/B2_gnpc_cox_cdr_worsening_30aptamer_noPC_sensitivity.csv
        ./results/B2_gnpc_cox_cdr_worsening_30aptamer_with_edu_sensitivity.csv

Requires: pandas, numpy, lifelines, statsmodels  (pip install lifelines statsmodels)
"""
import os, warnings, re
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings('ignore')

BASE = '.'                                   # run from the project root (containing ./data and ./results)
DATA = f'{BASE}/data'
OUT  = f'{BASE}/results'
PCS  = ['PC1', 'PC2', 'PC3', 'PC4', 'PC5']
os.makedirs(OUT, exist_ok=True)

# ── 30-aptamer discovery signature (from 3.LMM.R -> lmm_signature_30.csv) ────
plmm = pd.read_csv(f'{OUT}/lmm_signature_30.csv')
plmm['gene'] = plmm['protein'].str.split('.').str[0]   # first '.'-token, as in discovery

def to_colname(p):
    # R protein name  EDA2R.SL005233 / ITGAV.ITGB3.SL002726  ->  matrix column
    #                 EDA2R:SL005233 / ITGAV|ITGB3:SL002726
    m = re.search(r'\.SL\d+', p)
    if not m: return None
    return p[:m.start()].replace('.', '|') + ':' + p[m.start()+1:]
plmm['col'] = plmm['protein'].apply(to_colname)

prot_hdr = pd.read_csv(f'{DATA}/SomalogicProteins_clean_EDTA_plasma_v4.1_remove_outlier_iqr_log2_imput_knn.csv',
                       nrows=0)
plmm = plmm[plmm['col'].isin(prot_hdr.columns)].copy()
print(f'Signature aptamer mapped to protein matrix: {len(plmm)} / 30')
cols_to_load = plmm['col'].tolist()

# ── Load meta + selected protein columns + PCs (positionally row-aligned) ────
meta = pd.read_csv(f'{DATA}/SomalogicMeta_clean_EDTA_plasma_v4.1_remove_outlier_iqr_with_imputed_cdr_cdr_based_dx.csv')
prot = pd.read_csv(f'{DATA}/SomalogicProteins_clean_EDTA_plasma_v4.1_remove_outlier_iqr_log2_imput_knn.csv',
                   usecols=cols_to_load)
pca  = pd.read_csv(f'{DATA}/SomalogicProteins_clean_EDTA_plasma_v4.1_remove_outlier_iqr_log2_knn_imput_PCA.csv',
                   usecols=PCS)
assert len(meta) == len(prot) == len(pca), 'row-count mismatch; position alignment invalid'
df = pd.concat([meta.reset_index(drop=True), prot.reset_index(drop=True),
                pca.reset_index(drop=True)], axis=1)
df['age_at_visit'] = pd.to_numeric(df['age_at_visit'], errors='coerce')
df['baseline_age'] = df.groupby('person_id')['age_at_visit'].transform('min')
df['time_years']   = df['age_at_visit'] - df['baseline_age']
df['cdr_val']      = pd.to_numeric(df['computed_cdr'], errors='coerce')

bl = df[df['sequential_visit_number'] == 1].copy()
bl_cdr = bl.groupby('person_id')['cdr_val'].mean().rename('bl_cdr')
bl_age = bl.groupby('person_id')['baseline_age'].first().rename('bl_age')
bl_pr  = bl.groupby('person_id')[cols_to_load].mean()
bl_pc  = bl.groupby('person_id')[PCS].mean()
bl_meta = bl.groupby('person_id').first()[['sex','years_of_education','contributor_code_meta']]\
            .rename(columns={'contributor_code_meta':'site'})
base = pd.concat([bl_cdr, bl_age, bl_meta, bl_pc, bl_pr], axis=1).reset_index()

# ── Per-person event/time (CDR worsening above baseline) ────────────────────
def per_person(g, bcdr):
    follow = g[g['time_years'] > 0].sort_values('time_years')
    last_t = g['time_years'].max()
    if last_t <= 0 or pd.isna(bcdr): return None
    w = follow[follow['cdr_val'] > bcdr]
    return (w['time_years'].iloc[0], 1) if len(w) > 0 else (last_t, 0)

rows = []
for pid, g in df.groupby('person_id'):
    ev = per_person(g, bl_cdr.get(pid, np.nan))
    if ev is None: continue
    rows.append({'person_id': pid, 't': ev[0], 'event': ev[1]})
ev_df = pd.DataFrame(rows)

cox_in = base.merge(ev_df, on='person_id', how='inner')
cox_in['sex'] = pd.to_numeric(cox_in['sex'], errors='coerce')
cox_in['edu_clean'] = pd.to_numeric(cox_in['years_of_education'], errors='coerce').replace(-1, np.nan)
cox_in['bl_cdr_cat'] = pd.cut(cox_in['bl_cdr'], bins=[-0.01, 0.0, 0.5, 3.5],
                              labels=['CDR0','CDR0.5','CDR1+']).astype(str)
print(f'Cox-eligible persons: {len(cox_in)}')


def fit_cox(d, col, scope, include_edu=False, include_pc=True):
    base_cols = ['t','event','bl_age','sex','bl_cdr_cat','site', col]
    if include_pc:  base_cols = base_cols + PCS
    if include_edu: base_cols.insert(4, 'edu_clean')
    sub = d[base_cols].dropna().copy()
    if len(sub) < 30 or sub['event'].sum() < 10:
        return {'scope':scope,'protein':col,'N':len(sub),'n_events':int(sub['event'].sum()),
                'HR':np.nan,'HR_lo':np.nan,'HR_hi':np.nan,'beta':np.nan,'se':np.nan,'p':np.nan}
    sub['prot_z'] = (sub[col] - sub[col].mean()) / sub[col].std()
    sub = sub.drop(columns=[col])
    sub = pd.get_dummies(sub, columns=['bl_cdr_cat','site'], drop_first=True, dtype=float)
    nun = sub.nunique()
    sub = sub.drop(columns=[c for c in nun.index if nun[c] < 2 and c not in ('t','event')])
    try:
        cph = CoxPHFitter(); cph.fit(sub, duration_col='t', event_col='event', show_progress=False)
        s = cph.summary.loc['prot_z']
        return {'scope':scope,'protein':col,'N':len(sub),'n_events':int(sub['event'].sum()),
                'HR':float(s['exp(coef)']),'HR_lo':float(s['exp(coef) lower 95%']),
                'HR_hi':float(s['exp(coef) upper 95%']),
                'beta':float(s['coef']),'se':float(s['se(coef)']),'p':float(s['p'])}
    except Exception as e:
        return {'scope':scope,'protein':col,'N':len(sub),'n_events':int(sub['event'].sum()),
                'HR':np.nan,'HR_lo':np.nan,'HR_hi':np.nan,'beta':np.nan,'se':np.nan,'p':np.nan,
                'error':str(e)[:80]}

scopes = {
    'CN+MCI':    cox_in[cox_in['bl_cdr'] <= 0.5],
    'CN+MCI+AD': cox_in,
    'CN-only':   cox_in[cox_in['bl_cdr'] == 0],
}
for nm, scp in scopes.items():
    print(f'  {nm}: N={len(scp)}, events={int(scp["event"].sum())}')


def run(include_edu, tag, include_pc=True):
    print(f'\n=== Run [{tag}] include_edu={include_edu} include_pc={include_pc} ===')
    results = []
    for sname, scp in scopes.items():
        for c in cols_to_load:
            results.append(fit_cox(scp, c, sname, include_edu=include_edu, include_pc=include_pc))
    res = pd.DataFrame(results)
    plmm_lite = plmm[['col','gene','quadrant','beta_main','beta_int']]\
                    .rename(columns={'col':'protein','beta_main':'lmm_beta_main','beta_int':'lmm_beta_int'})
    res = res.merge(plmm_lite, on='protein', how='left')
    res['fdr_BH_scope'] = np.nan
    for s in res['scope'].unique():
        msk = (res['scope'] == s) & res['p'].notna()
        if msk.sum() > 0:
            res.loc[msk, 'fdr_BH_scope'] = multipletests(res.loc[msk, 'p'].values, method='fdr_bh')[1]
    res['dir_consistent'] = ((res['quadrant'] == 'Q3') & (res['HR'] < 1)) | \
                            ((res['quadrant'] == 'Q1') & (res['HR'] > 1))
    res = res[['scope','gene','protein','quadrant','N','n_events','HR','HR_lo','HR_hi',
               'beta','se','p','fdr_BH_scope','lmm_beta_main','lmm_beta_int','dir_consistent']]
    return res.sort_values(['scope','p']).reset_index(drop=True)


# Main run: PC1-5 adjusted, NO education (consistency with discovery LMM)
res_main = run(include_edu=False, tag='PCadj no-edu (MAIN)', include_pc=True)
res_main.to_csv(f'{OUT}/B2_gnpc_cox_cdr_worsening_30aptamer.csv', index=False)
print(f'\nSaved MAIN (PC-adjusted): {OUT}/B2_gnpc_cox_cdr_worsening_30aptamer.csv  ({len(res_main)} rows)')

# Sensitivity: legacy no-PC spec
res_nopc = run(include_edu=False, tag='no-PC sensitivity', include_pc=False)
res_nopc.to_csv(f'{OUT}/B2_gnpc_cox_cdr_worsening_30aptamer_noPC_sensitivity.csv', index=False)

# Sensitivity: WITH education (-1 cleaned to NaN), PC-adjusted
res_sens = run(include_edu=True, tag='with-edu sensitivity', include_pc=True)
res_sens.to_csv(f'{OUT}/B2_gnpc_cox_cdr_worsening_30aptamer_with_edu_sensitivity.csv', index=False)

# ── Summary ────────────────────────────────────────────────────────────────
for tag, R in [('MAIN (no-edu)', res_main), ('SENS (with-edu)', res_sens)]:
    print(f'\n--- {tag} ---')
    for s in scopes:
        sub = R[R['scope'] == s]
        print(f'  {s:12s} N_med={int(sub["N"].median())} ev_med={int(sub["n_events"].median())} '
              f'p<0.05={int((sub["p"]<0.05).sum()):>2d}/30  '
              f'FDR<0.05={int((sub["fdr_BH_scope"]<0.05).sum()):>2d}  '
              f'FDR<0.05 & dir={int(((sub["fdr_BH_scope"]<0.05) & sub["dir_consistent"]).sum()):>2d}')

print('\nMAIN CN+MCI top hits:')
print(res_main[(res_main['scope']=='CN+MCI') & res_main['p'].notna()]
        .sort_values('p').head(10)[['gene','quadrant','N','n_events','HR','p','fdr_BH_scope','dir_consistent']]
        .to_string(index=False))
