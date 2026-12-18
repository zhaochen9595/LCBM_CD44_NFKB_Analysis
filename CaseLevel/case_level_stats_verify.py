from pathlib import Path
import os
from collections import Counter
import json, re, math
import numpy as np
import pandas as pd
from scipy import stats
from openpyxl import load_workbook
from sklearn.metrics import cohen_kappa_score
from statsmodels.stats.multitest import multipletests

PACKAGE = Path(__file__).resolve().parent
UP = Path(os.environ.get('JBO_RAW_DIR', str(PACKAGE / 'raw_input')))
WORK = Path(os.environ.get('JBO_OUTPUT_DIR', str(PACKAGE / 'recomputed')))
WORK.mkdir(parents=True, exist_ok=True)
# WORK is defined above from JBO_OUTPUT_DIR
MARKERS = ['SPP1', 'CD44', 'p65', 'RANKL', 'RUNX2', 'CTSK']


def read_reader(filename, reader):
    ws = load_workbook(UP / filename, data_only=True)['现场计数评分表']
    df = pd.DataFrame(list(ws.iter_rows(min_row=2, values_only=True)),
                      columns=[c.value for c in ws[1]])
    df['CaseID'] = df['病理号'].astype(str).str.strip().replace({'2026-30762': '2026-30763'})
    df['marker'] = df['抗体'].astype(str).str.strip()
    df['region_label'] = df['区域类型'].astype(str)
    df['region'] = np.where(df['region_label'].str.contains('交界', na=False), 'IF', 'PA')
    df['excel_row'] = np.arange(2, len(df) + 2)
    df['reader'] = reader
    return df


readers = [
    read_reader('IHC现场计数工作簿（双盲评分人1）.xlsx', 'R1'),
    read_reader('IHC现场计数工作簿（双盲评分人2）.xlsx', 'R2')
]
old = pd.read_csv(PACKAGE / 'data' / 'ST2_22case_locked.csv').set_index('CaseID')
case_map = {c: ('2026-30763' if c == '2026-30762' else c) for c in old.index}
core_raw_ids = list(case_map.values())


def proportion_category(percent):
    if percent <= 4:
        return 0
    if percent <= 25:
        return 1
    if percent <= 50:
        return 2
    if percent <= 75:
        return 3
    return 4


def ctsk_irs(row):
    match = re.search(r'破骨细胞数(\d+)/视野(\d+)', str(row['破骨细胞数/视野']))
    if not match:
        return np.nan
    numerator, denominator = map(int, match.groups())
    return proportion_category(100 * numerator / denominator) * float(row['SI(0-3)'])


def values_for(df, case, marker):
    q = df[(df.CaseID == case) & (df.marker == marker)].copy()
    if marker == 'CTSK':
        q['value'] = q.apply(ctsk_irs, axis=1)
    else:
        q['value'] = pd.to_numeric(q['IRS(自动)'], errors='coerce')
    return q


def observer_summary(df, case, marker):
    q = values_for(df, case, marker)
    interface = q.loc[q.region == 'IF', 'value'].mean()
    parenchyma = q.loc[q.region == 'PA', 'value'].mean()
    rate_if = (pd.to_numeric(q.loc[q.region == 'IF', '阳性细胞数'], errors='coerce') /
               pd.to_numeric(q.loc[q.region == 'IF', '计数总数'], errors='coerce'))
    rate_pa = (pd.to_numeric(q.loc[q.region == 'PA', '阳性细胞数'], errors='coerce') /
               pd.to_numeric(q.loc[q.region == 'PA', '计数总数'], errors='coerce'))
    if marker == 'p65':
        # The recorded positive-cell count is nuclear-specific only for N or N+C
        # fields; purely cytoplasmic fields contribute zero nuclear-positive cells.
        rate_if = rate_if.where(q.loc[q.region == 'IF', 'p65定位'].isin(['N+C', 'N']), 0.0)
        rate_pa = rate_pa.where(q.loc[q.region == 'PA', 'p65定位'].isin(['N+C', 'N']), 0.0)
    positive_rate_if = rate_if.mean()
    positive_rate_pa = rate_pa.mean()
    return {'IF': interface, 'PA': parenchyma, 'd': interface - parenchyma,
            'positive_rate_IF': positive_rate_if, 'positive_rate_PA': positive_rate_pa,
            'raw_positive_direction': positive_rate_if - positive_rate_pa}


records = []
observer_records = []
activation_detail = []
for old_case, raw_case in case_map.items():
    rec = {'CaseID': raw_case}
    for marker in MARKERS:
        summaries = [observer_summary(df, raw_case, marker) for df in readers]
        for region in ['IF', 'PA']:
            rec[f'{marker}_{region}'] = float(np.mean([s[region] for s in summaries]))
        rec[f'{marker}_d'] = rec[f'{marker}_IF'] - rec[f'{marker}_PA']
        for reader, summary in zip(['R1', 'R2'], summaries):
            observer_records.append({'CaseID': raw_case, 'reader': reader, 'marker': marker, **summary})
    activation_flags = []
    for df in readers:
        q = df[(df.CaseID == raw_case) & (df.marker == 'p65') & (df.region == 'IF')]
        irs_ok = bool((pd.to_numeric(q['IRS(自动)'], errors='coerce') >= 4).all())
        localisation_ok = bool(q['p65定位'].isin(['N+C', 'N']).all())
        activation_flags.append(irs_ok and localisation_ok)
    rec['p65_activated'] = 'Activated' if all(activation_flags) else 'Non-activated'
    rec['SPP1_enriched_main'] = 'Yes' if rec['SPP1_d'] > 0 else 'No'
    spp1_obs = [observer_summary(df, raw_case, 'SPP1') for df in readers]
    adjudicated = rec['SPP1_d'] == 0 and all(s['raw_positive_direction'] > 0 for s in spp1_obs)
    rec['SPP1_enriched_adjud'] = 'Yes' if rec['SPP1_enriched_main'] == 'Yes' or adjudicated else 'No'
    activation_detail.append({'CaseID': raw_case, 'R1': activation_flags[0], 'R2': activation_flags[1],
                              'final': rec['p65_activated'],
                              'raw_positive_direction_R1': spp1_obs[0]['raw_positive_direction'],
                              'raw_positive_direction_R2': spp1_obs[1]['raw_positive_direction'],
                              'adjudicated_zero_delta': adjudicated})
    records.append(rec)

st2 = pd.DataFrame(records).set_index('CaseID')
st2.to_csv(WORK / 'ST2_22case_rebuilt.csv')
obs = pd.DataFrame(observer_records)
obs.to_csv(WORK / 'observer_region_values.csv', index=False)
pd.DataFrame(activation_detail).to_csv(WORK / 'activation_and_adjudication_audit.csv', index=False)

# Cell-level source differences against the uploaded ST2.
source_diffs = []
for old_case, raw_case in case_map.items():
    if old_case != raw_case:
        source_diffs.append({'field': 'CaseID', 'old': old_case, 'new': raw_case})
    for col in old.columns[:18]:
        a, b = float(old.loc[old_case, col]), float(st2.loc[raw_case, col])
        if not np.isclose(a, b, atol=1e-9):
            source_diffs.append({'CaseID': old_case, 'field': col, 'old': a, 'new': b})
for col in ['p65_activated', 'SPP1_enriched_main', 'SPP1_enriched_adjud']:
    for old_case, raw_case in case_map.items():
        if old.loc[old_case, col] != st2.loc[raw_case, col]:
            source_diffs.append({'CaseID': old_case, 'field': col,
                                 'old': old.loc[old_case, col], 'new': st2.loc[raw_case, col]})
(WORK / 'ST2_source_changes.json').write_text(json.dumps(source_diffs, ensure_ascii=False, indent=2), encoding='utf-8')


def quartiles(a):
    return np.percentile(np.asarray(a, float), [25, 75], method='linear')


def cohen_d(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    nx, ny = len(x), len(y)
    sp = np.sqrt(((nx - 1) * x.var(ddof=1) + (ny - 1) * y.var(ddof=1)) / (nx + ny - 2))
    return (x.mean() - y.mean()) / sp


def mw_cdf(k, m, n):
    if k < 0:
        return 0.0
    def counts(mm, nn):
        dp = [[None for _ in range(nn + 1)] for _ in range(mm + 1)]
        dp[0][0] = np.array([1.0])
        for a in range(mm + 1):
            for b in range(nn + 1):
                if a == 0 and b == 0:
                    continue
                arr = None
                if a > 0 and dp[a - 1][b] is not None:
                    prev = dp[a - 1][b]
                    arr = np.zeros(len(prev) + b)
                    arr[b:] += prev
                if b > 0 and dp[a][b - 1] is not None:
                    prev = dp[a][b - 1]
                    if arr is None:
                        arr = np.zeros(len(prev))
                    if len(arr) < len(prev):
                        arr = np.pad(arr, (0, len(prev) - len(arr)))
                    arr[:len(prev)] += prev
                dp[a][b] = arr
        return dp[mm][nn]
    c = counts(m, n)
    c = c / c.sum()
    kk = min(int(np.floor(k)), len(c) - 1)
    return float(c[:kk + 1].sum())


def qwilcox(p, m, n):
    for q in range(m * n + 1):
        if mw_cdf(q, m, n) >= p:
            return q
    return m * n


def hl_rank_ci(x, y):
    differences = np.sort((np.asarray(x)[:, None] - np.asarray(y)[None, :]).ravel())
    hl = float(np.median(differences))
    q = qwilcox(0.025, len(x), len(y))
    if q == 0:
        return hl, float(differences[0]), float(differences[-1]), q
    return hl, float(differences[q - 1]), float(differences[len(differences) - q]), q


def group_summary(x, y, bootstrap=False, seed=20261217):
    x, y = np.asarray(x, float), np.asarray(y, float)
    u, p = stats.mannwhitneyu(x, y, alternative='two-sided', method='asymptotic')
    hl, low, high, q = hl_rank_ci(x, y)
    result = {
        'n_activated': len(x), 'n_nonactivated': len(y),
        'activated_median': float(np.median(x)),
        'activated_Q1': float(quartiles(x)[0]), 'activated_Q3': float(quartiles(x)[1]),
        'nonactivated_median': float(np.median(y)),
        'nonactivated_Q1': float(quartiles(y)[0]), 'nonactivated_Q3': float(quartiles(y)[1]),
        'activated_mean': float(x.mean()), 'activated_SD': float(x.std(ddof=1)),
        'nonactivated_mean': float(y.mean()), 'nonactivated_SD': float(y.std(ddof=1)),
        'U': float(u), 'P': float(p), 'cohen_d': float(cohen_d(x, y)),
        'rank_biserial': float(2 * u / (len(x) * len(y)) - 1),
        'HL': hl, 'HL_CI95_low': low, 'HL_CI95_high': high, 'HL_q': int(q)
    }
    if bootstrap:
        rng = np.random.default_rng(seed)
        chunks = []
        for _ in range(100):
            bx = rng.choice(x, size=(10000, len(x)), replace=True).mean(axis=1)
            by = rng.choice(y, size=(10000, len(y)), replace=True).mean(axis=1)
            chunks.append(bx - by)
        differences = np.concatenate(chunks)
        result['bootstrap_mean_difference'] = float(x.mean() - y.mean())
        result['bootstrap_CI95_low'] = float(np.percentile(differences, 2.5))
        result['bootstrap_CI95_high'] = float(np.percentile(differences, 97.5))
        result['bootstrap_resamples'] = len(differences)
        result['bootstrap_seed'] = seed
    return result


activated = st2.p65_activated.eq('Activated')
results = {'n': len(st2), 'n_activated': int(activated.sum()),
           'activated_cases': st2.index[activated].tolist(), 'source_changes': source_diffs,
           'group_summaries': {}}
for name, col in [('SPP1_delta', 'SPP1_d'), ('CD44_delta', 'CD44_d'),
                  ('SPP1_interface', 'SPP1_IF'), ('SPP1_parenchyma', 'SPP1_PA'),
                  ('CTSK_delta', 'CTSK_d')]:
    results['group_summaries'][name] = group_summary(st2.loc[activated, col], st2.loc[~activated, col],
                                                       bootstrap=name in ['SPP1_delta', 'CD44_delta'])

# Paired regional comparisons.
table2_rows = []
for marker in MARKERS:
    delta = st2[f'{marker}_d'].to_numpy(float)
    nonzero = delta[delta != 0]
    w = stats.wilcoxon(nonzero, alternative='two-sided', method='approx', correction=False)
    table2_rows.append({'Marker': marker,
                        'Interface_median': float(st2[f'{marker}_IF'].median()),
                        'Interface_Q1': float(quartiles(st2[f'{marker}_IF'])[0]),
                        'Interface_Q3': float(quartiles(st2[f'{marker}_IF'])[1]),
                        'Parenchyma_median': float(st2[f'{marker}_PA'].median()),
                        'Parenchyma_Q1': float(quartiles(st2[f'{marker}_PA'])[0]),
                        'Parenchyma_Q3': float(quartiles(st2[f'{marker}_PA'])[1]),
                        'Delta_median': float(np.median(delta)),
                        'Delta_Q1': float(quartiles(delta)[0]), 'Delta_Q3': float(quartiles(delta)[1]),
                        'positive_pairs': int((delta > 0).sum()), 'nonzero_pairs': len(nonzero),
                        'Wilcoxon_W': float(w.statistic), 'Wilcoxon_P': float(w.pvalue)})
table2 = pd.DataFrame(table2_rows).set_index('Marker')
table2.to_csv(WORK / 'Table2_recalculated.csv')
results['paired_comparisons'] = table2.reset_index().to_dict('records')

# Pair fields biologically, not by Excel row: the two source workbooks do not
# order every case identically. Repeat occurrence distinguishes repeat scoring.
r1, r2 = readers
for df in (r1, r2):
    df['occurrence'] = df.groupby(['CaseID', 'marker', '视野序号']).cumcount()
paired = r1.merge(r2, on=['CaseID', 'marker', '视野序号', 'occurrence'], suffixes=('_R1', '_R2'))
paired = paired[paired.CaseID.isin(core_raw_ids)]
# Table 2 positivity uses the final merged regional values, matching ST2.
positivity = {}
for marker in MARKERS:
    # The uploaded Table 2 applies IRS >= 4 to every marker, including CTSK;
    # any-detectable-signal is a different definition and is not substituted.
    positivity[marker] = int(((st2[f'{marker}_IF'] >= 4) |
                              (st2[f'{marker}_PA'] >= 4)).sum())
results['positive_cases'] = positivity

# Agreement from independent observer rows and case-level observer values.
def icc21(matrix):
    a = np.asarray(matrix, float)
    a = a[~np.isnan(a).any(axis=1)]
    n, k = a.shape
    mean_rows = a.mean(axis=1)
    mean_cols = a.mean(axis=0)
    grand = a.mean()
    msr = k * ((mean_rows - grand) ** 2).sum() / (n - 1)
    msc = n * ((mean_cols - grand) ** 2).sum() / (k - 1)
    mse = ((a - mean_rows[:, None] - mean_cols[None, :] + grand) ** 2).sum() / ((n - 1) * (k - 1))
    return (msr - mse) / (msr + (k - 1) * mse + k * (msc - mse) / n), n

agreement = {}
for marker in MARKERS:
    q = paired[paired.marker == marker].copy()
    if marker == 'CTSK':
        for suffix in ['_R1', '_R2']:
            q[f'CTSK_IRS{suffix}'] = q.apply(
                lambda row: ctsk_irs(pd.Series({
                    '破骨细胞数/视野': row[f'破骨细胞数/视野{suffix}'],
                    'SI(0-3)': row[f'SI(0-3){suffix}']
                })), axis=1)
        # Field-level positivity follows the same CTSK IRS >= 4 rule used in ST3.
        c1 = q['CTSK_IRS_R1'] >= 4
        c2 = q['CTSK_IRS_R2'] >= 4
    else:
        c1 = pd.to_numeric(q['IRS(自动)_R1']) >= 4
        c2 = pd.to_numeric(q['IRS(自动)_R2']) >= 4
    kappa = None if c1.nunique() == 1 or c2.nunique() == 1 else float(cohen_kappa_score(c1, c2))
    om = obs[obs.marker == marker].pivot(index='CaseID', columns='reader', values='d')
    case_kappa = float(cohen_kappa_score(om.R1 > 0, om.R2 > 0))
    icc, n_icc = icc21(om[['R1', 'R2']].to_numpy()) if marker != 'CTSK' else (None, None)
    agreement[marker] = {'field_kappa': kappa, 'field_agreed': int((c1 == c2).sum()),
                         'field_pairs': len(q), 'case_kappa_delta_above_zero': case_kappa,
                         'case_agreed': int(((om.R1 > 0) == (om.R2 > 0)).sum()),
                         'case_n': len(om), 'ICC21': icc, 'ICC_n': n_icc}
results['agreement'] = agreement
(WORK / 'agreement_recalculated.json').write_text(json.dumps(agreement, ensure_ascii=False, indent=2), encoding='utf-8')

# Leave-one-case-out diagnostics.
loo_rows = []
for case in st2.index:
    keep = st2.index != case
    aa = activated & keep
    nn = (~activated) & keep
    row = {'Omitted_case': case, 'Omitted_group': st2.loc[case, 'p65_activated']}
    for label, col in [('SPP1', 'SPP1_d'), ('CD44', 'CD44_d')]:
        s = group_summary(st2.loc[aa, col], st2.loc[nn, col])
        for key in ['U', 'P', 'HL', 'rank_biserial', 'cohen_d']:
            row[f'{label}_{key}'] = s[key]
    loo_rows.append(row)
loo = pd.DataFrame(loo_rows)
loo.to_csv(WORK / 'LOO_22case.csv', index=False)
results['LOO'] = loo_rows
results['LOO_summary'] = {}
for marker in ['SPP1', 'CD44']:
    results['LOO_summary'][marker] = {
        'P_min': float(loo[f'{marker}_P'].min()), 'P_max': float(loo[f'{marker}_P'].max()),
        'P_max_case': loo.loc[loo[f'{marker}_P'].idxmax(), 'Omitted_case'],
        'P_le_005': int((loo[f'{marker}_P'] <= 0.05).sum()),
        'HL_min': float(loo[f'{marker}_HL'].min()), 'HL_max': float(loo[f'{marker}_HL'].max()),
        'r_min': float(loo[f'{marker}_rank_biserial'].min()),
        'r_max': float(loo[f'{marker}_rank_biserial'].max())
    }

# Correlations, including the IHC regional p65 nuclear proportion.
regional_p65 = []
for case in st2.index:
    rates = [observer_summary(df, case, 'p65')['positive_rate_IF'] for df in readers]
    regional_p65.append(np.mean(rates))
regional_p65 = np.asarray(regional_p65)
results['SPP1_CD44_spearman'] = dict(zip(['rho', 'P'], map(float, stats.spearmanr(st2.SPP1_d, st2.CD44_d))))
results['regional_SPP1_p65_spearman'] = dict(zip(['rho', 'P'], map(float, stats.spearmanr(st2.SPP1_IF, regional_p65))))
st2['p65_interface_nuclear_proportion_IHC'] = regional_p65
st2.to_csv(WORK / 'ST2_22case_rebuilt_with_regional_p65.csv')

# Dichotomous analyses and Firth logistic regression.
def firth_logistic(X, y, max_iter=1000, tol=1e-10):
    X, y = np.asarray(X, float), np.asarray(y, float)
    beta = np.zeros(X.shape[1])
    for iteration in range(max_iter):
        eta = X @ beta
        p = 1 / (1 + np.exp(-np.clip(eta, -35, 35)))
        w = np.clip(p * (1 - p), 1e-12, None)
        info = X.T @ (X * w[:, None])
        hat_w = w * np.sum((X @ np.linalg.inv(info)) * X, axis=1)
        score = X.T @ (y - p + hat_w * (0.5 - p))
        step = np.linalg.solve(info, score)
        beta_new = beta + step
        if np.max(np.abs(step)) < tol:
            beta = beta_new
            break
        beta = beta_new
    p = 1 / (1 + np.exp(-np.clip(X @ beta, -35, 35)))
    w = np.clip(p * (1 - p), 1e-12, None)
    info = X.T @ (X * w[:, None])
    se = np.sqrt(np.diag(np.linalg.inv(info)))
    return beta, se, iteration + 1

dichotomous = {}
for definition, col in [('main', 'SPP1_enriched_main'), ('adjudicated', 'SPP1_enriched_adjud')]:
    enriched = st2[col].eq('Yes')
    a = int((enriched & activated).sum())
    b = int((enriched & ~activated).sum())
    c = int((~enriched & activated).sum())
    d = int((~enriched & ~activated).sum())
    or_mle, fisher_p = stats.fisher_exact([[a, b], [c, d]], alternative='two-sided')
    X = np.column_stack([np.ones(len(st2)), enriched.astype(int).to_numpy()])
    y = activated.astype(int).to_numpy()
    beta, se, iterations = firth_logistic(X, y)
    dichotomous[definition] = {'table_enriched_activated_enriched_nonactivated_nonenriched_activated_nonenriched_nonactivated': [a, b, c, d],
                               'Fisher_OR': float(or_mle), 'Fisher_P': float(fisher_p),
                               'Firth_OR': float(np.exp(beta[1])), 'Firth_beta': float(beta[1]),
                               'Firth_SE': float(se[1]), 'Firth_CI95_low': float(np.exp(beta[1] - 1.96 * se[1])),
                               'Firth_CI95_high': float(np.exp(beta[1] + 1.96 * se[1])),
                               'iterations': iterations}
results['dichotomous'] = dichotomous

# Multiplex immunofluorescence from raw, unrounded H/G and K/J values.
ws = load_workbook(UP / '三标荧光染色评分工作表.xlsx', data_only=True)['②ST5计数工作表']
mif = pd.DataFrame(list(ws.iter_rows(min_row=2, values_only=True)), columns=[c.value for c in ws[1]])
mif = mif[mif['病例编号(A)'].notna()].copy()
mif['CaseID'] = mif['病例编号(A)'].astype(str).str.strip().replace({'2026-30762': '2026-30763'})
mif['proximal_fraction'] = pd.to_numeric(mif['SPP1近邻数(H)']) / pd.to_numeric(mif['候选细胞数(G)'])
mif['p65_nuclear_rate'] = pd.to_numeric(mif['p65核阳性数(K)']) / pd.to_numeric(mif['DAPI核总数(J)'])
mif['DAPI'] = pd.to_numeric(mif['DAPI核总数(J)'])
mif['candidate'] = pd.to_numeric(mif['候选细胞数(G)'])
case_rows = []
for case in st2.index:
    q = mif[mif.CaseID == case]
    interface = q[q['视野类型(C)'] == '界面']
    parenchyma = q[q['视野类型(C)'] == '实质']
    case_rows.append({'CaseID': case,
                      'proximal_IF': interface.proximal_fraction.mean(),
                      'proximal_PA': parenchyma.proximal_fraction.mean(),
                      'p65_IF': interface.p65_nuclear_rate.mean(),
                      'p65_PA': parenchyma.p65_nuclear_rate.mean(),
                      'DAPI_IF': interface.DAPI.mean(), 'DAPI_PA': parenchyma.DAPI.mean(),
                      'candidate_IF_mean': interface.candidate.mean(),
                      'n_interface_fields': len(interface), 'n_parenchymal_fields': len(parenchyma)})
mcase = pd.DataFrame(case_rows).set_index('CaseID')
mcase.to_csv(WORK / 'mIF_case_level_unrounded.csv')
results['mIF'] = {}
results['mIF']['fields'] = {'n_rows': len(mif), 'n_cases': mif.CaseID.nunique(),
                            'n_interface': int((mif['视野类型(C)'] == '界面').sum()),
                            'n_parenchymal': int((mif['视野类型(C)'] == '实质').sum()),
                            'mean_candidates_per_interface_field': float(mif.loc[mif['视野类型(C)'] == '界面', 'candidate'].mean()),
                            'reader_agreement_min': float(pd.to_numeric(mif['一致率%(O)']).min()),
                            'reader_agreement_max': float(pd.to_numeric(mif['一致率%(O)']).max()),
                            'reader_agreement_mean': float(pd.to_numeric(mif['一致率%(O)']).mean())}
paired_w = stats.wilcoxon(mcase.proximal_IF - mcase.proximal_PA, method='exact', correction=False)
results['mIF']['interface_vs_parenchyma'] = {
    'interface_mean': float(mcase.proximal_IF.mean()), 'interface_SD': float(mcase.proximal_IF.std(ddof=1)),
    'parenchyma_mean': float(mcase.proximal_PA.mean()), 'parenchyma_SD': float(mcase.proximal_PA.std(ddof=1)),
    'higher_cases': int((mcase.proximal_IF > mcase.proximal_PA).sum()),
    'Wilcoxon_W': float(paired_w.statistic), 'Wilcoxon_P': float(paired_w.pvalue)}
results['mIF']['proximal_by_activation'] = group_summary(mcase.loc[activated, 'proximal_IF'], mcase.loc[~activated, 'proximal_IF'])
results['mIF']['p65_rate_by_activation'] = group_summary(mcase.loc[activated, 'p65_IF'], mcase.loc[~activated, 'p65_IF'])
results['mIF']['proximal_SPP1_spearman'] = dict(zip(['rho', 'P'], map(float, stats.spearmanr(mcase.proximal_IF, st2.SPP1_d))))
results['mIF']['proximal_p65_spearman'] = dict(zip(['rho', 'P'], map(float, stats.spearmanr(mcase.proximal_IF, mcase.p65_IF))))
results['mIF']['within_case_change_spearman'] = dict(zip(['rho', 'P'], map(float, stats.spearmanr(mcase.proximal_IF - mcase.proximal_PA,
                                                                                                mcase.p65_IF - mcase.p65_PA))))

def partial_spearman(x, y, z):
    rx, ry, rz = map(lambda v: stats.rankdata(np.asarray(v, float)), [x, y, z])
    X = np.column_stack([np.ones(len(rz)), rz])
    ex = rx - X @ np.linalg.lstsq(X, rx, rcond=None)[0]
    ey = ry - X @ np.linalg.lstsq(X, ry, rcond=None)[0]
    r = float(np.corrcoef(ex, ey)[0, 1])
    n = len(rx)
    t = r * np.sqrt((n - 3) / (1 - r * r))
    p = float(2 * stats.t.sf(abs(t), n - 3))
    return {'rho': r, 'P': p}

results['mIF']['DAPI_adjusted_partial_interface'] = partial_spearman(mcase.proximal_IF, mcase.p65_IF, mcase.DAPI_IF)
results['mIF']['DAPI_adjusted_partial_parenchyma'] = partial_spearman(mcase.proximal_PA, mcase.p65_PA, mcase.DAPI_PA)
# Audit the six apparent unadjusted P values used in the uploaded FDR statement.
six_p = [results['mIF']['interface_vs_parenchyma']['Wilcoxon_P'],
         results['mIF']['proximal_by_activation']['P'],
         results['mIF']['p65_rate_by_activation']['P'],
         results['mIF']['proximal_SPP1_spearman']['P'],
         results['mIF']['proximal_p65_spearman']['P'],
         results['mIF']['within_case_change_spearman']['P']]
results['mIF']['six_test_P_values_audit'] = six_p
results['mIF']['six_test_BH_adjusted_audit'] = multipletests(six_p, method='fdr_bh')[1].tolist()

results['ST5_basic_audit'] = {'n_rows': int(len(mif)), 'n_cases': int(mif.CaseID.nunique()), 'confirmed_last_case': '2026-30763'}

# Save JSON-safe output.
def clean(obj):
    if isinstance(obj, dict):
        return {str(k): clean(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [clean(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return None if np.isnan(obj) else float(obj)
    if isinstance(obj, float) and math.isnan(obj):
        return None
    return obj

(WORK / 'statistics_22case.json').write_text(json.dumps(clean(results), ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps(clean({k: v for k, v in results.items() if k not in ['LOO']}), ensure_ascii=False, indent=2))
print('\nLOO SPP1:')
print(loo[['Omitted_case', 'Omitted_group', 'SPP1_U', 'SPP1_P', 'SPP1_HL', 'SPP1_rank_biserial']].to_string(index=False))
