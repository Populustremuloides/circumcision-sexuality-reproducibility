"""Secondary checks of partner histories and specific practices (S5)."""
import json
from pathlib import Path
import sys
import warnings
import numpy as np
import pandas as pd
import patsy
import statsmodels.api as sm
from scipy.special import expit
from scipy.stats import t
from statsmodels.stats.multitest import multipletests
from statsmodels.tools.sm_exceptions import PerfectSeparationWarning
from design import Survey

OUT = Path("results")
BASE = 'circ + age10 + I(age10**2) + C(cycle) + C(race) + C(education) + foreign_born'
RESIDENCE = BASE.replace('foreign_born', 'C(residence)')
LANGUAGE = RESIDENCE + ' + nonenglish'
COMMON = ['circ', 'age10', 'cycle', 'race', 'education', 'foreign_born']
METRICS = ['beta', 'p0', 'p1', 'rd', 'log_pr']



def derive(d):
    d = d.copy()
    route = []
    d['residence'] = np.nan
    d.loc[d.foreign_born.eq(0), 'residence'] = 0
    d.loc[d.foreign_born.eq(1) & d.DMDYRSUS.between(1, 3), 'residence'] = 1
    d.loc[d.foreign_born.eq(1) & d.DMDYRSUS.between(4, 9), 'residence'] = 2
    d['nonenglish'] = d.acasi_language.map({1: 0., 2: 1., 3: 1.})
    yes, no = d.SXQ809.eq(1), d.SXQ809.eq(2)
    np.testing.assert_allclose(d.msm_ever, d.SXQ809.map({1: 1., 2: 0.}), equal_nan=True)
    female_no = d[['SXQ800', 'SXQ803', 'SXQ806']].eq(2).all(axis=1)
    female_yes = d[['SXQ800', 'SXQ803', 'SXQ806']].eq(1).any(axis=1)
    for raw, name in [('SXD171', 'female_count'), ('SXQ410', 'male_count'), ('SXQ550', 'male_year_count')]:
        # Threshold endpoints are unaffected by 100+/2000+ top codes.
        values = d[raw].where(d[raw].between(0, 2000))
        assert values.dropna().eq(values.dropna().round()).all()
        unexpected = d[raw].notna() & ~d[raw].isin([77777, 99999]) & values.isna()
        assert not unexpected.any(), (raw, d.loc[unexpected, raw].unique())
        d[name] = values
    d['oral_male'] = d.SXQ853.map({1: 1., 2: 0.}).where(yes)
    d.loc[no, 'oral_male'] = 0.
    d['oral_female'] = d.SXQ803.map({1: 1., 2: 0.})
    # Only documented, affirmative negative screening responses imply zero.
    d.loc[no, ['male_count', 'male_year_count']] = 0.
    d.loc[~(yes | no), ['male_count', 'male_year_count']] = np.nan
    d.loc[female_no, 'female_count'] = 0.
    # A valid direct count is informative even if a preceding item is missing.
    d['partial_screen'] = (~(female_yes | female_no)) & d.female_count.notna()
    conflicts = {
        'no_male_screen_positive_lifetime': no & d.SXQ410.between(1, 2000),
        'no_male_screen_positive_year': no & d.SXQ550.between(1, 2000),
        'no_male_screen_positive_oral': no & d.SXQ853.eq(1),
        'yes_male_screen_zero_lifetime': yes & d.SXQ410.eq(0),
        'year_exceeds_lifetime': yes & d.male_year_count.gt(d.male_count),
        'no_female_screen_positive_count': female_no & d.SXD171.between(1, 2000),
        'yes_female_screen_zero_count': female_yes & d.SXD171.eq(0),
    }
    affected = {
        'no_male_screen_positive_lifetime': ['male_count'],
        'no_male_screen_positive_year': ['male_year_count'],
        'no_male_screen_positive_oral': ['oral_male'],
        'yes_male_screen_zero_lifetime': ['male_count'],
        'year_exceeds_lifetime': ['male_year_count'],
        'no_female_screen_positive_count': ['female_count'],
        'yes_female_screen_zero_count': ['female_count'],
    }
    for label, mask in conflicts.items():
        for cycle in d.cycle.unique():
            route.append(dict(cycle=cycle, rule=label, n=int((mask & d.eligible & d.cycle.eq(cycle)).sum())))
        d.loc[mask, affected[label]] = np.nan
    for count, outcome in [('female_count', 'female_multiple'), ('male_count', 'male_multiple')]:
        d[outcome] = d[count].ge(2).astype(float).where(d[count].notna())
    d['male_recent'] = d.male_year_count.ge(1).astype(float).where(d.male_year_count.notna())
    d['heterosexual'] = d.combined.eq(0)
    pd.DataFrame(route).to_csv(OUT / 'routing_audit.csv', index=False)
    return d

def checked_fit(Y, X, w, start=None):
    with warnings.catch_warnings():
        warnings.simplefilter('error', PerfectSeparationWarning)
        f = sm.GLM(Y, X, family=sm.families.Binomial(), freq_weights=w).fit(
            start_params=start, tol=1e-11, maxiter=100)
    if not f.converged:
        raise ValueError('GLM did not converge')
    bread = X.T @ ((w * f.fittedvalues * (1 - f.fittedvalues))[:, None] * X)
    condition = np.linalg.cond(bread)
    if not np.isfinite(condition) or condition >= 1e10:
        raise ValueError(f'Unstable information matrix, condition={condition:g}')
    if np.max(np.abs(X.T @ (w * (Y - f.fittedvalues)))) >= 1e-6:
        raise ValueError('Score residual exceeds tolerance')
    return f, condition


class Runner:
    def __init__(self, d, era):
        self.d, self.era = d.reset_index(drop=True), era
        self.s = Survey(self.d)
        self.models, self.flows, self.validation, self.replicates = [], [], [], {}
        self.rep_psus, self.rep_factors = [], []
        for ids in self.s.strata:
            for deleted in ids:
                self.rep_psus.append((ids, deleted))
                self.rep_factors.append((len(ids) - 1) / len(ids))
        self.rep_factors = np.asarray(self.rep_factors)

    def variance(self, point, reps):
        return np.sum(self.rep_factors[:, None] * (reps - point) ** 2, axis=0)

    def model(self, label, outcome, rhs, population, extra=()):
        d = self.d
        mask = d.eligible & population
        for step, variables in [('population', []), ('known_circ', ['circ']),
                                ('known_outcome', ['circ', outcome]),
                                ('common_complete_cases', COMMON + [outcome] + list(extra))]:
            m = mask & d[variables].notna().all(axis=1)
            self.flows.append(dict(era=self.era, model=label, step=step, n=int(m.sum()),
                                   weighted_population=float(d.loc[m, 'weight'].sum())))
        mask &= d[COMMON + [outcome] + list(extra)].notna().all(axis=1)
        y, x = patsy.dmatrices(f'{outcome} ~ {rhs}', d.loc[mask], return_type='dataframe')
        idx, X, Y = x.index.to_numpy(), x.to_numpy(), y.iloc[:, 0].to_numpy()
        c = d.loc[idx, 'circ'].to_numpy()
        w = d.loc[idx, 'weight'].to_numpy()
        w /= w.mean()
        row = dict(era=self.era, model=label, outcome=outcome, formula=f'{outcome} ~ {rhs}',
                   n=len(idx), events=int(Y.sum()), n_uncirc=int((c == 0).sum()), n_circ=int((c == 1).sum()),
                   events_uncirc=int(Y[c == 0].sum()), events_circ=int(Y[c == 1].sum()),
                   parameters=X.shape[1], status='not_estimable')
        for value, suffix in [(0, 'uncirc'), (1, 'circ')]:
            row['raw_prevalence_' + suffix] = np.average(Y[c == value], weights=w[c == value]) if (c == value).any() else np.nan
        m = np.zeros(len(d), dtype=bool)
        m[idx] = True
        df = self.s.domain_df(m) - X.shape[1] + 1
        row['df'] = df
        result = dict(row=row, idx=idx, point=None, reps=None, df=df)
        try:
            assert df > 0 and np.linalg.matrix_rank(X) == X.shape[1], 'Insufficient df or rank-deficient model'
            assert set(c) == {0, 1} and set(Y) == {0, 1}, 'No exposure or outcome variation'
            fit, cond = checked_fit(Y, X, w)
            j = list(x.columns).index('circ')
            X0, X1 = X.copy(), X.copy()
            X0[:, j], X1[:, j] = 0., 1.

            def estimate(f, weights):
                p0 = np.average(expit(X0 @ f.params), weights=weights)
                p1 = np.average(expit(X1 @ f.params), weights=weights)
                return np.array([f.params[j], p0, p1, p1 - p0, np.log(p1 / p0)])

            point = estimate(fit, w)
            result['point'] = point
            row.update(dict(zip(METRICS, point)))
            row['condition'] = cond
            reference, _ = self.s.model(outcome, rhs, m, label)
            np.testing.assert_allclose(point[0], reference['beta'], atol=1e-9)
            row['taylor_se_beta'] = reference['se']
            scale_fit, _ = checked_fit(Y, X, w * 3)
            np.testing.assert_allclose(estimate(scale_fit, w * 3), point, atol=1e-8)
            codes = self.s.codes[idx]
            reps, failures = [], []
            for ids, deleted in self.rep_psus:
                rw = w.copy()
                rw[np.isin(codes, ids)] *= len(ids) / (len(ids) - 1)
                rw[codes == deleted] = 0.
                try:
                    rf, _ = checked_fit(Y, X, rw, fit.params)
                    reps.append(estimate(rf, rw))
                except (ValueError, AssertionError, np.linalg.LinAlgError, PerfectSeparationWarning) as e:
                    reps.append(np.full(5, np.nan))
                    failures.append(dict(deleted_psu=str(self.s.units.iloc[deleted].psu), error=str(e)))
            row['replicate_failures'] = len(failures)
            if failures:
                row['error'] = json.dumps(failures)
                self.validation.append(dict(model=label, failures=failures))
            else:
                reps = np.asarray(reps)
                result['reps'] = reps
                self.replicates[label] = reps
                se = np.sqrt(self.variance(point, reps))
                critical = t.ppf(.975, df)
                row['status'] = 'estimated'
                for k, name in enumerate(METRICS):
                    row[name + '_se'] = se[k]
                    row[name + '_low'] = point[k] - critical * se[k]
                    row[name + '_high'] = point[k] + critical * se[k]
                for name, k in [('odds_ratio', 0), ('prevalence_ratio', 4)]:
                    row[name] = np.exp(point[k])
                    row[name + '_low'], row[name + '_high'] = np.exp(point[k] + np.array([-1, 1]) * critical * se[k])
                row['jackknife_taylor_ratio'] = se[0] / reference['se']
                self.validation.append(dict(model=label, scale_invariance=True,
                    original_taylor_point_agreement=True, jackknife_taylor_ratio=row['jackknife_taylor_ratio'],
                    condition=cond, complete_replicates=len(reps)))
        except (ValueError, AssertionError, np.linalg.LinAlgError, PerfectSeparationWarning) as e:
            row['error'] = str(e)
        self.models.append(row)
        print(self.era, label, row['status'], 'n=', row['n'], 'replicate_failures=', row.get('replicate_failures'), flush=True)
        return result

    def contrast(self, number, name, results, metric, transform='identity'):
        row = dict(era=self.era, test=number, comparison=name, status='not_estimable', scale=transform)
        row['models'] = ','.join(r['row']['model'] for r in results)
        row['n'] = results[0]['row']['n']
        row['df'] = min(r['df'] for r in results)
        assert all(np.array_equal(r['idx'], results[0]['idx']) for r in results), 'Paired comparison sample mismatch'
        if all(r['point'] is not None for r in results):
            point = float(metric(*[r['point'] for r in results]))
            row['point_on_test_scale'] = point
            row['estimate'] = np.exp(point) if transform == 'ratio' else point
        if all(r['reps'] is not None for r in results):
            reps = np.array([metric(*a) for a in zip(*[r['reps'] for r in results])])
            variance = np.sum(self.rep_factors * (reps - point) ** 2)
            se = np.sqrt(variance)
            df = row['df']
            critical = t.ppf(.975, df)
            lo, hi = point - critical * se, point + critical * se
            row.update(status='estimated', se=se, p_value=float(2 * t.sf(abs(point / se), df)),
                       ci_low=np.exp(lo) if transform == 'ratio' else lo,
                       ci_high=np.exp(hi) if transform == 'ratio' else hi)
        return row

    def run(self):
        d = self.d
        allmen = d.eligible
        het = d.heterosexual
        tests = []
        for pop, label in [(allmen, 'all'), (het, 'heterosexual')]:
            self.model('culture_' + label + '_M0_available', 'msm_ever', BASE, pop)
            models = [self.model('culture_' + label + '_' + name, 'msm_ever', rhs, pop,
                                 ['residence', 'nonenglish'])
                      for name, rhs in [('M0', BASE), ('M1', RESIDENCE), ('M2', LANGUAGE)]]
            if label == 'all':
                tests.append(self.contrast(1, 'Reduction in adjusted prevalence difference',
                                           [models[0], models[2]], lambda a, b: a[3] - b[3]))
        oral = [self.model('oral_' + sex, outcome, BASE, het, ['oral_male', 'oral_female'])
                for sex, outcome in [('male', 'oral_male'), ('female', 'oral_female')]]
        tests.append(self.contrast(2, 'Male versus female oral prevalence-ratio contrast', oral,
                                   lambda a, b: a[4] - b[4], 'ratio'))
        for number, label, outcome, pop in [
            (3, 'female_multiple', 'female_multiple', het),
            (4, 'male_multiple_conditional', 'male_multiple', het & d.msm_ever.eq(1)),
            (5, 'male_recent_conditional', 'male_recent', het & d.msm_ever.eq(1)),
        ]:
            model = self.model(label, outcome, BASE, pop)
            tests.append(self.contrast(number, label, [model], lambda a: a[0], 'ratio'))
        tests = pd.DataFrame(tests)
        tests['p_holm'] = multipletests(tests.p_value.fillna(1), method='holm')[1]
        tests['failed_test_placeholder_for_holm'] = tests.status.ne('estimated')
        return tests



def practice(d):
    s=Survey(d)
    y=d.SXQ809.eq(1)
    n=d.SXQ809.eq(2)
    for key,var in [('anal_lifetime','SXQ836'), ('anal_year','SXQ841'),('oral_year','SXQ627')]:
        d[key]=d[var].gt(0).astype(float).where(y & d[var].between(0,2000))
    d['oral_lifetime']=d.oral_male
    for form in ('oral','anal'):
        lt,yr=form+'_lifetime',form+'_year'
        d.loc[n,[lt,yr]]=0.
        assert not (d.eligible & d[lt].eq(0) & d[yr].eq(1)).any()
        d.loc[d[lt].eq(0),yr]=0.
    assert not (d.eligible & n & (d.SXQ836.between(1,2000)|d.SXQ853.eq(1))).any()
    rows=[]
    for group,sel in [('all_men',d.eligible),('lifetime_msm',d.eligible & y)]:
        for key in ('anal_lifetime','oral_lifetime','anal_year','oral_year'):
            r,domain=s.model(key,BASE,sel,'full')
            rows.append(dict(r,population=group))
    main=pd.DataFrame(rows)
    main['p_holm_all_eight']=multipletests(main.p_value,method='holm')[1]
    main.to_csv(OUT/'practices.csv',index=False)

def jackknife(survey, details, key, j):
    """Delete one complete PSU at a time, with the original stratum sizes."""
    X = details['X']
    Y = details['outcome']
    W = details['normalized_weights']
    ix = details['indices']
    units = survey.codes[ix]
    beta = details['coefficients']
    total, boundary, nrep = 0., 0, 0
    for block in survey.strata:
        for deleted in block:
            nrep += 1
            rw = W.copy()
            rw[np.isin(units, block)] *= len(block)/(len(block)-1)
            rw[units == deleted] = 0
            x, y, w, b = X, Y, rw, beta.copy()
            # When every remaining observation in the reference education
            # category has y=0, its fitted probabilities tend to zero.
            # Fit on the remaining categories with their own intercepts.
            if key == 'gay':
                education = [i for i,name in enumerate(details['columns']) if name.startswith('C(education)')]
                other = X[:,education].sum(axis=1)>0
                if (rw[~other] @ Y[~other]) == 0:
                    boundary += 1
                    x, y, w = X[other,1:], Y[other], rw[other]
                    b[education] += b[0]
                    b = b[1:]
            for _ in range(50):
                p = expit(x @ b)
                score = x.T @ (w*(y-p))
                if np.max(np.abs(score)) < 1e-8:
                    break
                b += np.linalg.solve(x.T @ (x*(w*p*(1-p))[:,None]), score)
            else:
                raise ValueError('A jackknife fit did not converge')
            target = b[j-(X.shape[1]-x.shape[1])]
            total += (len(block)-1)/len(block)*(target-beta[j])**2
    return total**.5, nrep, boundary



def verify_models(d):
    # Compare all seven single-equation regressions with the R survey fits.
    ref=pd.read_csv(OUT/'estimates.csv').set_index('key')
    checks=[]
    for key in ('behavior','combined','gay','bi','behavior_het','behavior_gb','interaction'):
        x=d.copy() if key=='behavior' else d.loc[d.year>=2001].reset_index(drop=True)
        x['weight']=x.w2/8 if key!='behavior' else x.w2.where(x.year>2001,2*x.w4)/9
        y=key if key in ('combined','gay','bi') else 'msm_ever'
        target=x.eligible.copy()
        if key in ('behavior_gb','behavior_het'):
            target=target & x.combined.eq(int(key=='behavior_gb'))
        rhs=BASE+(' + combined + circ:combined' if key=='interaction' else '')
        survey=Survey(x)
        result,mask,details=survey.model(y,rhs,target,key,return_fit=True)
        j=details['columns'].index('circ:combined' if key=='interaction' else 'circ')
        beta=details['coefficients'][j]
        se=details['covariance'][j,j]**.5
        r=ref.loc[key]
        assert r.n==mask.sum() and r.events==result['events'] and r.df==result['residual_df']
        np.testing.assert_allclose([beta,se],[r.log_estimate,r.se],atol=1e-7,rtol=0)
        jk,nrep,limiting=jackknife(survey,details,key,j)
        checks.append(dict(key=key,log_estimate=beta,se=se,n=int(mask.sum()),events=result['events'],
                           jackknife_se=jk,replicates=nrep,limiting_fits=limiting))
    pd.DataFrame(checks).to_csv(OUT/'python_checks.csv',index=False)

def main():
    d=pd.read_csv(sys.argv[1]).rename(columns={'behavior':'msm_ever','educ':'education',
        'born_elsewhere':'foreign_born','resyears':'DMDYRSUS','lang':'acasi_language'})
    d['cycle']=d.year
    d['stratum']=d.year*10000+d.strata
    d['psu']=d.stratum*100+d.psu
    assert d.eligible.dtype==bool and not d.seqn.duplicated().any()
    verify_models(d)
    d=derive(d.loc[d.year>=2009].reset_index(drop=True))
    d['weight']=d.w2/4
    practice(d)
    models,tests=[],[]
    for last in (2015,2013):
        g=d[d.year<=last].copy()
        g.weight=g.w2/g.year.nunique()
        runner=Runner(g,'2009-'+str(last+1))
        test=runner.run()
        test.loc[test.status!='estimated',['estimate','p_holm','point_on_test_scale']]=np.nan
        tests.append(test)
        models.extend(runner.models)
    pd.concat(tests,ignore_index=True).to_csv(OUT/'partner_tests.csv',index=False)
    pd.DataFrame(models).to_csv(OUT/'partner_fits.csv',index=False)
    print('Seven Python/R comparisons, eight practice models and two sets of partner-history checks completed.')

if __name__=='__main__':
    main()
