"""Independent, cross-platform reproduction of Section 6.1 from the released draws.

No Baltamatica installation is required. All model estimates use the observations;
the archived results are used only for checks and the record-split illustration.
"""
from pathlib import Path
import argparse

import numpy as np
import pandas as pd
from scipy import optimize, stats

HERE = Path(__file__).resolve().parent
DATA = HERE / 'deidentified_data'
REF = HERE / 'results'
TERMS = ['Intercept', 'Week_within', 'Week_within2', 'Week_between', 'BMI_c']
MODELS = ['M1_OLS_linear','M2_OLS_interaction','WB_M3_RI_WB2','WB_M4_RS_WB2']


def check(name, observed, expected, tol):
    left, right = np.asarray(observed, float), np.asarray(expected, float)
    if left.shape != right.shape or not np.allclose(left, right, atol=tol, rtol=0):
        raise ValueError(f'{name}: result is outside the reference tolerance ({tol})')


def read_draws(workbook):
    """Read the first sheet locally and mirror the inclusion rules in prepare_q1_data.m."""
    raw = pd.read_excel(workbook, sheet_name=0, engine='openpyxl', dtype=object)
    if raw.shape[1] < 27 or len(raw) != 1082:
        raise ValueError('Expected 1082 rows on sheet 1 of the original competition attachment.')

    def value(index):
        return pd.to_numeric(raw.iloc[:, index - 1], errors='coerce')

    code = raw.iloc[:, 1].astype('string').str.strip()
    token = raw.iloc[:, 9].astype('string').str.strip().str.extract(
        r'(?i)^(\d+)\s*w\s*(?:\+\s*(\d+))?$')
    days = token[1].fillna('0').astype(float)
    weeks = token[0].astype(float) + days / 7
    valid = (code.notna() & code.ne('') & weeks.between(0, 45) & days.between(0, 6)
             & value(11).between(10, 60) & value(4).between(100, 220)
             & value(5).between(30, 250) & value(22).between(0, 1)
             & value(12).gt(0) & value(15).gt(0) & value(13).between(0, 1)
             & value(14).between(0, 1) & value(27).between(0, 1))
    rows = pd.DataFrame(dict(patient_id=code.rank(method='dense').astype(int),
                             draw=value(9), Week=weeks, BMI=value(11), Y=100 * value(22)))
    groups = rows.loc[valid].groupby(['patient_id', 'draw'], sort=True)
    ok = groups.Week.nunique() == 1
    check('raw draws / inconsistent draws', [len(groups), (~ok).sum()], [1021, 1], 0)
    # No patient codes, sample identifiers, dates or row numbers are exported.
    return groups.median().loc[ok].reset_index().drop(columns='draw')


def design(d, training):
    """Use the complete, known week schedule for both train and held-out subjects."""
    week, bmi = d.Week.to_numpy(), d.BMI.to_numpy()
    individual = d.groupby('patient_id').Week.transform('mean').to_numpy()
    grand = d.loc[training].groupby('patient_id').Week.mean().mean()
    u, v = week - individual, individual - grand
    w, b = week - week[training].mean(), bmi - bmi[training].mean()
    intercept = np.ones(len(week))
    x1 = np.column_stack([intercept, w, b])
    x2 = np.column_stack([x1, w * b])
    wb = np.column_stack([intercept, u, u**2, v, b])
    return x1, x2, wb


def mixed(x, y, ids, slope, reml=False):
    """Profile the Gaussian (restricted) likelihood over the random-effect covariance.

    For subject i, V_i / sigma^2 = I + Z_i L L' Z_i'. Padding each small subject
    block with zero design/response rows and identity variance leaves determinants
    and GLS cross-products unchanged. Only observed records count towards df.
    """
    n, p = x.shape
    groups, sizes = np.unique(ids, return_counts=True)
    stack = np.zeros((len(groups), int(sizes.max()), p + 1))
    for i, key in enumerate(groups):
        idx = ids == key
        stack[i, :sizes[i]] = np.column_stack([x[idx], y[idx]])
    z = stack[:, :, :2 if slope else 1]
    df = n - p if reml else n

    def evaluate(theta, full=False):
        L = (np.array([[theta[0], 0], [theta[1], theta[2]]])
             if slope else np.array([[theta[0]]]))
        zl = z @ L
        v = np.eye(stack.shape[1]) + zl @ zl.swapaxes(1, 2)
        normal = (stack.swapaxes(1, 2) @ np.linalg.solve(v, stack)).sum(axis=0)
        xx, xy = normal[:-1, :-1], normal[:-1, -1]
        beta = np.linalg.solve(xx, xy)
        s2 = (normal[-1, -1] - xy @ beta) / df
        deviance = np.linalg.slogdet(v)[1].sum() + df * (1 + np.log(2 * np.pi * s2))
        if reml:
            deviance += np.linalg.slogdet(xx)[1]
        if not full:
            return deviance
        return beta, s2 * np.linalg.inv(xx), s2 * (L @ L.T), s2, deviance

    start = [1.0, 0., 0.2] if slope else [1.0]
    fit = optimize.minimize(evaluate, start, method='Nelder-Mead',
                            options={'maxiter': 1500, 'xatol': 1e-7, 'fatol': 1e-8})
    if not fit.success or not np.isfinite(fit.fun):
        raise RuntimeError(f'Mixed model did not converge: {fit.message}')
    return evaluate(fit.x, full=True)


def fit_models(d, out):
    y, ids = d.Y.to_numpy(), d.patient_id.to_numpy()
    x1, _, x = design(d, np.ones(len(d), dtype=bool))
    beta = np.linalg.lstsq(x1, y, rcond=None)[0]
    r2 = 1 - np.sum((y - np.einsum('ij,j->i', x1, beta))**2) / np.sum((y - y.mean())**2)
    corr = np.corrcoef(d.Week, y)[0, 1]
    check('Pearson and M1 R2', [corr, r2], [0.1376, 0.0465], 0.00005)
    print(f'Pearson r={corr:.4f}, M1 R2={r2:.4f}')
    reference = pd.read_csv(REF/'ML_REML_comparison.tsv', sep='\t')
    r2_reference = pd.read_csv(REF/'mixed_model_R2_comparison.tsv', sep='\t').set_index('model')
    fits = []
    for slope, model in enumerate(MODELS[2:]):
        *_, ml = mixed(x, y, ids, slope)
        count = x.shape[1] + (3 if slope else 1) + 1
        aic, bic = ml + 2 * count, ml + np.log(len(d)) * count
        ref = reference.loc[(reference.model == model) & (reference.fit_method == 'ML')].iloc[0]
        check(model + ' ML', [aic, bic], [ref.AIC, ref.BIC], 0.001)
        beta, cov, g, s2, _ = mixed(x, y, ids, slope, True)
        z = x[:, :2 if slope else 1]
        vf = np.var(np.einsum('ij,j->i', x, beta), ddof=1)
        vr = np.mean(np.sum((z @ g) * z, axis=1))
        total = vf + vr + s2
        r_m, r_c = vf / total, (vf + vr) / total
        check(model + ' R2', [r_m, r_c],
              r2_reference.loc[model, ['marginal_R2','conditional_R2']], 0.00005)
        fits.append(dict(model=model, ML_AIC=aic, ML_BIC=bic, marginal_R2=r_m,
                         conditional_R2=r_c, var_intercept=g[0, 0], var_residual=s2,
                         var_slope=g[-1, -1] if slope else 0., cov_intercept_slope=g[0,-1] if slope else 0.))
        print(f'{model}: ML AIC={aic:.1f} BIC={bic:.1f}, REML R2={r_m:.3f}/{r_c:.3f}')
    # The second REML fit is WB-M4, the inferential model of Table 6.
    se = np.sqrt(np.diag(cov))
    df = len(d) - x.shape[1]
    half = stats.t.ppf(.975, df) * se
    tab = pd.DataFrame(dict(term=TERMS, estimate=beta, SE=se, CI95_lower=beta-half,
                            CI95_upper=beta+half, p_value=2*stats.t.sf(abs(beta/se), df)))
    ref = pd.read_csv(REF/'final_WB_M4_REML_fixed_effects.tsv', sep='\t')
    if list(ref.term) != TERMS or not (tab.p_value < 0.001).all():
        raise ValueError('Table 6 terms or p-values are inconsistent.')
    check('Table 6', tab.iloc[:, 1:5], ref.iloc[:, 1:5], 0.00002)
    contrast = np.array([0, -1, 0, 1, 0])
    diff = contrast @ beta
    pval = 2*stats.t.sf(abs(diff)/np.sqrt(contrast @ cov @ contrast), df)
    check('WB-M4 random covariance', g, np.loadtxt(REF/'final_REML_random_covariance.csv', delimiter=','), 2e-5)
    check('WB-M4 fixed covariance', cov, np.loadtxt(REF/'final_REML_fixed_covariance.csv', delimiter=','), 2e-6)
    check('WB-M4 variance and eigenvalue', [s2, np.linalg.eigvalsh(g).min()], [1.653, .056], .0005)
    if not 0 <= pval < .001:
        raise ValueError('Unexpected within-between contrast p-value.')
    icc = g[0,0] / (g[0,0] + s2)
    check('within vs between and ICC', [diff,icc], [-.770,.799], .0005)
    print(f'WB-M4: ICC={icc:.3f}, between-within={diff:.3f}, p={pval:.3g}')
    pd.DataFrame(fits).to_csv(out/'model_comparison.tsv', sep='\t', index=False)
    tab.to_csv(out/'table6_refit.tsv', sep='\t', index=False)
    pd.DataFrame([dict(n=len(y), subjects=len(np.unique(ids)), pearson=corr,
                       M1_R2=r2, ICC=icc, contrast=diff, contrast_p=pval)]).to_csv(
                       out/'case_summary.tsv', sep='\t', index=False)
    print('Table 6:', ', '.join(f'{b:.4f}' for b in beta))


def cross_validate(d, out):
    assignment = pd.read_csv(DATA/'group_cv_folds.csv').set_index('woman_id')
    if not assignment.index.is_unique or set(assignment.index) != set(d.patient_id) or set(assignment.group_cv_fold) != set(range(1,6)):
        raise ValueError('Expected exactly one fold per patient and five nonempty folds.')
    folds = d.patient_id.map(assignment.group_cv_fold).to_numpy()
    y, ids = d.Y.to_numpy(), d.patient_id.to_numpy()
    error = np.full((len(d), 4), np.nan)
    rows = []
    for fold in range(1,6):
        train = folds != fold
        test = ~train
        x1, x2, wb = design(d, train)
        for j, x in enumerate((x1, x2, wb, wb)):
            if j < 2:
                beta = np.linalg.lstsq(x[train], y[train], rcond=None)[0]
            else:
                beta = mixed(x[train], y[train], ids[train], j == 3)[0]
            # Held-out patients have no estimated random effects.
            e = y[test] - np.einsum('ij,j->i', x[test], beta)
            error[test,j] = e
            rows.append(dict(model=MODELS[j], fold=fold, test_records=int(test.sum()),
                             RMSE=np.sqrt(np.mean(e**2)), MAE=np.mean(abs(e))))
    keys = ['model','fold']
    actual = pd.DataFrame(rows).set_index(keys).sort_index()
    frozen = pd.read_csv(REF/'group_cv_refined_fold_metrics.tsv', sep='\t').set_index(keys).sort_index()
    if not actual.index.equals(frozen.index):
        raise ValueError('Fold/model labels do not match the archive.')
    check('20 group CV fits', actual, frozen[actual.columns], 0.00005)
    actual.to_csv(out/'group_cv_folds_refit.tsv', sep='\t')
    sd = actual.groupby(level='model')[['RMSE','MAE']].std(ddof=1).loc[MODELS]
    metrics = pd.DataFrame(dict(model=MODELS, pooled_RMSE=np.sqrt(np.mean(error**2, axis=0)),
                                pooled_MAE=np.mean(abs(error), axis=0),
                                fold_RMSE_SD=sd.RMSE.to_numpy(), fold_MAE_SD=sd.MAE.to_numpy()))
    frozen_summary = pd.read_csv(REF/'group_cv_refined.tsv', sep='\t')
    cols = ['pooled_RMSE','pooled_MAE','fold_RMSE_SD']
    ref = frozen_summary[frozen_summary.validation_scheme.str.startswith('group_')].set_index('model')
    check('pooled CV metrics', metrics[cols], ref.loc[MODELS,cols], .00005)
    check('fold MAE SD', sd.MAE, frozen.groupby(level='model').MAE.std().loc[MODELS], .00005)
    metrics.to_csv(out/'group_cv_refit.tsv', sep='\t', index=False)
    print(metrics.round(3).to_string(index=False))

    # Baltamatica's row-wise randperm is not interchangeable with NumPy's RNG.
    row = pd.read_csv(REF/'record_random_cv_refined_fold_metrics.tsv', sep='\t')
    if len(row) != 5 or row.test_records.sum() != len(d):
        raise ValueError('Incomplete record-level fold metrics.')
    coverage = row.test_records_with_same_patient_in_training.sum() / row.test_records.sum()
    rmse = np.sqrt(np.average(row.RMSE**2, weights=row.test_records))
    ref = frozen_summary[frozen_summary.validation_scheme.str.startswith('record_')].iloc[0]
    check('archived record CV', [coverage, rmse], [ref.leakage_fraction, ref.pooled_RMSE], 2e-6)
    pd.DataFrame([dict(overlap=coverage, pooled_RMSE=rmse)]).to_csv(
        out/'record_cv_from_archive.tsv', sep='\t', index=False)
    print(f'Record split (re-aggregated only): overlap={coverage:.2%}, RMSE={rmse:.3f}')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output-dir', type=Path, default=HERE.parent/'reproduction_output'/'case')
    ap.add_argument('--xlsx', type=Path, help='Optional original competition attachment (sheet 1)')
    args = ap.parse_args()
    out = args.output_dir.resolve()
    if out.is_relative_to(HERE):
        ap.error("Choose an output directory outside S2_2025C_Q1.")
    out.mkdir(parents=True, exist_ok=True)
    columns = ['patient_id','Week','BMI','Y']
    d = pd.read_csv(DATA/'analysis_draw_level_deidentified.tsv', sep='\t')[columns]
    if args.xlsx:
        original = read_draws(args.xlsx)
        check('cleaned XLSX vs archived analysis table', original[columns], d, 5.1e-7)
        d = original
        print('XLSX: 1082 records, 1021 draws, one excluded group, 1020 draws retained.')
    if len(d) != 1020 or d.patient_id.nunique() != 267 or not np.isfinite(d).all().all():
        raise ValueError('The case table should have 1020 complete draws and 267 patients.')
    fit_models(d, out)
    cross_validate(d, out)
    print('S2 PASS:', out)


if __name__ == '__main__':
    main()
