"""Six-gene Firth logistic nomograms, patient bootstrap calibration and DCA.

Run prepare_data.py first. This script has no network requirements.
The six genes and probe definitions are fixed before resampling. Median
thresholds are re-estimated in each bootstrap training set.
"""
from pathlib import Path
import argparse, json, sys, warnings
from collections import Counter
import numpy as np
import pandas as pd
from scipy.special import expit, logit
from scipy.optimize import minimize
from sklearn.metrics import roc_auc_score
from statsmodels.nonparametric.smoothers_lowess import lowess
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'outputs'
GENES = ['EPB41L3', 'TPST2', 'NR3C2', 'PDIA6', 'KIAA1715', 'AP3D1']
COHORTS = [('GSE38713', 'UC'), ('GSE98895', 'MS')]

def design(values, thresholds):
    return np.column_stack([np.ones(len(values)), (values > thresholds).astype(float)])

def components(beta, x, y):
    eta = x @ beta
    p = expit(eta)
    w = np.maximum(p * (1 - p), 1e-14)
    info = x.T @ (w[:, None] * x)
    sign, ld = np.linalg.slogdet(info)
    if sign <= 0:
        raise ValueError('Singular information')
    obj = np.sum(y * eta - np.logaddexp(0, eta)) + 0.5 * ld
    inv = np.linalg.inv(info)
    h = w * np.einsum('ij,jk,ik->i', x, inv, x)
    score = x.T @ (y - p + h * (0.5 - p))
    return obj, score, info

def firth(x, y):
    if np.linalg.matrix_rank(x) < x.shape[1]:
        raise ValueError('Rank-deficient design')
    if len(np.unique(y)) < 2:
        raise ValueError('Only one outcome class')
    beta = np.zeros(x.shape[1])
    for iteration in range(250):
        obj, score, info = components(beta, x, y)
        if np.max(np.abs(score)) < 1e-7:
            return beta
        step = np.linalg.solve(info, score)
        step *= min(1.0, 5 / max(np.max(np.abs(step)), 1e-15))
        for halving in range(35):
            proposal = beta + step * 0.5 ** halving
            if components(proposal, x, y)[0] >= obj - 1e-12:
                break
        else:
            raise ValueError('Firth step-halving failed')
        beta = proposal
    _, score, _ = components(beta, x, y)
    if np.max(np.abs(score)) < 1e-5:
        return beta
    # Independent optimizer solves the same penalized likelihood when adjusted
    # Fisher scoring is slow. This does not change the estimator or predictors.
    optimized = minimize(lambda b: -components(b, x, y)[0], beta,
                         jac=lambda b: -components(b, x, y)[1], method='BFGS',
                         options={'gtol': 1e-7, 'maxiter': 1000})
    if np.max(np.abs(components(optimized.x, x, y)[1])) < 1e-5:
        return optimized.x
    raise ValueError('Firth did not converge')

def smooth_calibration(p, y, grid):
    # No robustness iterations: a binary outcome must not be treated as outliers.
    # Average LOWESS values at tied predictions; do not extrapolate beyond support.
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        fit = lowess(y.astype(float), p, frac=0.8, it=0,
                     delta=0.0, return_sorted=True)
    fit = pd.DataFrame(fit, columns=['p', 'cal']).groupby('p', as_index=False)['cal'].mean()
    fit = fit.loc[np.isfinite(fit.cal)]
    if len(fit) < 2:
        return np.full(len(grid), np.nan)
    return np.interp(grid, fit.p, fit.cal, left=np.nan, right=np.nan)

def net_benefit(p, y, thresholds):
    positive = p[:, None] >= thresholds[None, :]
    tp = (positive * y[:, None]).sum(axis=0) / len(y)
    fp = (positive * (1 - y[:, None])).sum(axis=0) / len(y)
    return tp - fp * thresholds / (1 - thresholds)

def fit_cohort(gse, disease, B, seed):
    d = pd.read_csv(OUT / f'{gse}_six_gene_patient_input.csv')
    assert d.patient_id.is_unique and d.sample_id.is_unique
    values = d[GENES].to_numpy(float)
    y = d.outcome.to_numpy(int)
    cut = np.median(values, axis=0)
    x = design(values, cut)
    beta = firth(x, y)
    objective, score, _ = components(beta, x, y)
    # Independently verify the modified-score solution with generic optimization.
    ref = minimize(lambda b: -components(b, x, y)[0], beta + 0.03,
                   jac=lambda b: -components(b, x, y)[1], method='BFGS',
                   options={'gtol': 1e-7, 'maxiter': 1000})
    assert np.max(np.abs(score)) < 1e-5
    assert np.max(np.abs(ref.x - beta)) < 2e-4, (gse, ref.message)
    p = expit(x @ beta)
    grid = np.linspace(max(0.01, np.min(p)), min(0.99, np.max(p)), 150)
    thresholds = np.arange(0.01, 1.0, 0.01)
    app_cal = smooth_calibration(p, y, grid)
    app_nb = net_benefit(p, y, thresholds)
    app_auc = roc_auc_score(y, p)
    app_brier = np.mean((p-y)**2)
    rng = np.random.default_rng(seed)
    cal_optimism, nb_optimism, auc_optimism, brier_optimism = [], [], [], []
    indices, log = [], []
    failures = Counter()
    attempts = 0
    while len(indices) < B:
        attempts += 1
        if attempts > B * 4:
            raise RuntimeError('Too many failed resamples; inspect design')
        ix = rng.integers(0, len(y), len(y))  # Ordinary patient bootstrap.
        vb, yb = values[ix], y[ix]
        cb = np.median(vb, axis=0)
        xb = design(vb, cb)
        try:
            bb = firth(xb, yb)
        except (ValueError, np.linalg.LinAlgError) as e:
            failures[str(e)] += 1
            log.append({'attempt': attempts, 'status': 'failed', 'reason': str(e)})
            continue
        pb = expit(xb @ bb)
        po = expit(design(values, cb) @ bb)  # Freeze training cutoffs and coefficients.
        cal_optimism.append(smooth_calibration(pb, yb, grid) - smooth_calibration(po, y, grid))
        nb_optimism.append(net_benefit(pb, yb, thresholds) - net_benefit(po, y, thresholds))
        auc_optimism.append(roc_auc_score(yb, pb) - roc_auc_score(y, po))
        brier_optimism.append(np.mean((pb-yb)**2) - np.mean((po-y)**2))
        indices.append(ix)
        log.append({'attempt': attempts, 'status': 'success', 'reason': ''})
        if len(indices) % 200 == 0:
            print(gse, 'successful bootstrap', len(indices), 'attempts', attempts, flush=True)
    cal_optimism = np.asarray(cal_optimism)
    support = np.isfinite(cal_optimism).sum(axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        corr_cal = app_cal - np.nanmean(cal_optimism, axis=0)
    # Plot corrected calibration only where at least half the resamples have support.
    corr_cal[support < B * 0.5] = np.nan
    corr_nb = app_nb - np.mean(nb_optimism, axis=0)
    metrics = {'cohort': gse, 'disease': disease, 'n_patients': len(d),
               'n_cases': int(y.sum()), 'n_controls': int((1-y).sum()),
               'model': 'Firth logistic regression; 6 median-dichotomized genes',
               'bootstrap_successful': B, 'bootstrap_attempts': attempts,
               'bootstrap_failures': attempts-B,
               'apparent_AUC': app_auc,
               'optimism_corrected_AUC': app_auc - np.mean(auc_optimism),
               'apparent_Brier': app_brier,
               'optimism_corrected_Brier': app_brier - np.mean(brier_optimism),
               'max_absolute_adjusted_score': float(np.max(np.abs(score))),
               'seed': seed, 'observed_case_fraction': float(y.mean())}
    pd.DataFrame({'predicted_probability': grid, 'apparent': app_cal,
                  'bias_corrected': corr_cal, 'ideal': grid,
                  'bootstrap_support_n': support}).to_csv(OUT/f'{gse}_calibration_values.csv', index=False)
    pd.DataFrame({'threshold': thresholds, 'nomogram_apparent': app_nb,
                  'nomogram_bias_corrected': corr_nb,
                  'all': y.mean() - (1-y.mean()) * thresholds/(1-thresholds),
                  'none': np.zeros(len(thresholds))}).to_csv(OUT/f'{gse}_DCA_values.csv', index=False)
    scale = 100/np.max(np.abs(beta[1:]))
    table = pd.DataFrame({'gene': GENES, 'cutoff_median': cut, 'coefficient_High_vs_Low': beta[1:],
                          'odds_ratio_High_vs_Low': np.exp(beta[1:]),
                          'Low_points': np.maximum(0,-beta[1:])*scale,
                          'High_points': np.maximum(0,beta[1:])*scale})
    table.to_csv(OUT/f'{gse}_cutoffs_coefficients_points.csv', index=False)
    pred = d.copy()
    for i,g in enumerate(GENES):
        pred[g + '_level'] = np.where(values[:,i] > cut[i], 'High', 'Low')
    pred['predicted_probability'] = p
    pred['total_points'] = (x[:,1:] @ beta[1:] - np.minimum(beta[1:],0).sum())*scale
    pred.to_csv(OUT/f'{gse}_fitted_predictions.csv', index=False)
    np.savetxt(OUT/f'{gse}_bootstrap_indices.csv', np.asarray(indices), fmt='%d', delimiter=',',
               header='Rows are successful resamples; columns are zero-based patient row indices', comments='# ')
    pd.DataFrame(log).to_csv(OUT/f'{gse}_bootstrap_attempt_log.csv', index=False)
    model = {'cohort': gse, 'disease': disease, 'genes': GENES, 'intercept': beta[0],
             'coefficients': beta[1:].tolist(), 'median_cutoffs': cut.tolist(),
             'High_rule': 'expression > cutoff; Low otherwise', 'point_scale': scale,
             'minimum_linear_predictor': float(beta[0]+np.minimum(beta[1:],0).sum()),
             'failure_reasons': dict(failures), 'bootstrap': metrics}
    (OUT/f'{gse}_model.json').write_text(json.dumps(model, indent=2))
    print(json.dumps(metrics, indent=2), flush=True)
    return dict(gse=gse, disease=disease, d=d, beta=beta, cut=cut, grid=grid,
                app_cal=app_cal, corr_cal=corr_cal, thresholds=thresholds,
                app_nb=app_nb, corr_nb=corr_nb, metrics=metrics)

def panel_letter(ax, s):
    ax.text(-0.17, 1.035, s, transform=ax.transAxes, fontsize=17, fontfamily='DejaVu Serif')

def nomogram(ax, r, letter=None):
    beta = r['beta']
    sc = 100/np.max(np.abs(beta[1:]))
    points = np.abs(beta[1:])*sc
    total = points.sum()
    ax.set_xlim(-37, 104)
    ax.set_ylim(-0.3, 9.5)
    ax.axis('off')
    def line(y, end, ticks=None, labels=None, label=None, label_above=False):
        ax.plot([0,end],[y,y],color='black',lw=1.15)
        if label:ax.text(-35,y,label,va='center',fontsize=9.4)
        if ticks is not None:
            for i,t in enumerate(ticks):
                ax.plot([t,t],[y,y+0.10],color='black',lw=0.8)
                ax.text(t,y+(0.17 if label_above else -0.18),labels[i],ha='center',
                        va='bottom' if label_above else 'top',fontsize=8)
    line(8.8,100,np.arange(0,101,10),[str(i) for i in range(0,101,10)],'Points',True)
    for j,gene in enumerate(GENES):
        yy=7.8-j*0.86
        line(yy,points[j],label=gene)
        left,right=('Low','High') if beta[j+1]>=0 else ('High','Low')
        for xx,lab in [(0,left),(points[j],right)]:
            ax.plot([xx,xx],[yy,yy+0.12],color='black',lw=1)
            # For short axes, align text away from the endpoints to avoid overlap.
            short = points[j] < 12
            ha = ('right' if xx == 0 else 'left') if short else 'center'
            offset = (-0.5 if xx == 0 else 0.5) if short else 0
            ax.text(xx+offset,yy+0.13,lab,ha=ha,va='bottom',fontsize=8.3)
    tick_total=np.arange(0,total+1e-9,50 if total>200 else 25)
    if total-tick_total[-1] > 22:tick_total=np.append(tick_total,total)
    line(2.10,100,tick_total/total*100,[f'{t:.0f}' for t in tick_total],'Total Points')
    base=beta[0]+np.minimum(beta[1:],0).sum()
    prob_candidates=np.array([0.01,0.1,0.3,0.5,0.7,0.9,0.99])
    xp=(logit(prob_candidates)-base)*sc/total*100
    ok=(xp>=0)&(xp<=100)
    xx=xp[ok]; pp=prob_candidates[ok]
    # A plotted probability tick must map exactly to its total-points value.
    assert np.allclose(expit(base+xx/100*total/sc),pp)
    if len(xx):
        ax.plot([xx.min(),xx.max()],[0.88,0.88],color='black',lw=1.15)
        for k,(pos,p) in enumerate(zip(xx,pp)):
            ax.plot([pos,pos],[0.88,0.99],color='black',lw=.8)
            ax.text(pos,0.68,f'{p:g}',ha='center',va='top',fontsize=8)
    ax.text(-35,0.88,f'Pr({r["disease"]})',va='center',fontsize=9.4)
    ax.set_title(f'{r["disease"]}  ({r["gse"]})',fontsize=22,fontfamily='DejaVu Serif',pad=17)
    ax.text(0.5,0.01,f'{r["metrics"]["n_cases"]} cases / {r["metrics"]["n_controls"]} controls; one sample per patient',
            transform=ax.transAxes,ha='center',fontsize=8.6,color='0.25')
    if letter:panel_letter(ax,letter)

def calibration(ax,r,letter=None):
    ax.plot([0,1],[0,1],color='black',lw=1.25,ls=(0,(5,4)),label='Ideal')
    ax.plot(r['grid'],r['app_cal'],color='black',lw=1.5,ls=(0,(1,3)),label='Apparent')
    ax.plot(r['grid'],r['corr_cal'],color='black',lw=1.55,label='Bias-corrected')
    # Rug marks display actual fitted probability support.
    p=pd.read_csv(OUT/f'{r["gse"]}_fitted_predictions.csv').predicted_probability
    ax.plot(p,np.full(len(p),0.995),'|',color='0.55',markersize=5,markeredgewidth=.5)
    ax.set(xlim=(0,1),ylim=(0,1.02),xlabel='Predicted probability',ylabel='Observed probability')
    ax.xaxis.set_major_locator(MultipleLocator(.2));ax.yaxis.set_major_locator(MultipleLocator(.2))
    handles,labels=ax.get_legend_handles_labels()
    ax.legend([handles[i] for i in [1,2,0]],[labels[i] for i in [1,2,0]],loc='lower right',frameon=False,fontsize=9)
    ax.text(.035,.95,f'Patient bootstrap, B = {r["metrics"]["bootstrap_successful"]:,}',
            transform=ax.transAxes,va='top',fontsize=8.5)
    if letter:panel_letter(ax,letter)

def dca(ax,r,letter=None):
    t=r['thresholds'];prev=r['metrics']['observed_case_fraction']
    ax.set_axisbelow(True);ax.grid(color='#e8eaeb',linewidth=.9)
    ax.plot(t,r['app_nb'],color='#762f38',lw=1.2,ls=(0,(1,2)),label='Nomogram (apparent)')
    ax.plot(t,r['corr_nb'],color='#4d101c',lw=2,label='Nomogram (corrected)')
    ax.plot(t,prev-(1-prev)*t/(1-t),color='#9ca7a5',lw=1.3,label='All')
    ax.axhline(0,color='black',lw=1.1,label='None')
    low=min(-.10,float(np.min(r['corr_nb']))-.025)
    ax.set(xlim=(0,1),ylim=(low,prev+.06),xlabel='Threshold probability',ylabel='Net benefit (study mixture)')
    ax.xaxis.set_major_locator(MultipleLocator(.2))
    ax.legend(loc='lower left',frameon=True,facecolor='white',framealpha=1,
              edgecolor='0.3',fancybox=False,fontsize=8.3)
    cost=ax.secondary_xaxis(-.25,functions=(lambda x:x,lambda x:x))
    cost.set_xticks([.01,.2,.4,.6,.8,.99],['1:99','1:4','2:3','3:2','4:1','99:1'])
    cost.set_xlabel('Cost : benefit ratio',fontsize=9)
    cost.tick_params(labelsize=8)
    if letter:panel_letter(ax,letter)

def export_figures(results):
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,
                         'axes.linewidth':1.1,'axes.labelsize':10,
                         'xtick.direction':'out','ytick.direction':'out',
                         'pdf.fonttype':42,'ps.fonttype':42})
    fig,axes=plt.subplots(3,2,figsize=(12.8,14),gridspec_kw={'height_ratios':[1.1,1,1]})
    fig.subplots_adjust(left=.11,right=.97,bottom=.12,top=.94,wspace=.42,hspace=.37)
    for c,r in enumerate(results):
        nomogram(axes[0,c],r,'AB'[c])
        calibration(axes[1,c],r,'CD'[c])
        dca(axes[2,c],r,'EF'[c])
    fig.text(.5,.012,'Exploratory internal assessment; probabilities and net benefit refer to the sampled case-control mixture.',
             ha='center',fontsize=8.3,color='0.25')
    base=OUT/'UC_MS_six_gene_nomogram_calibration_DCA'
    fig.savefig(str(base)+'.pdf')
    fig.savefig(str(base)+'.png',dpi=300)
    fig.savefig(str(base)+'_600dpi.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
    fig.savefig(OUT/'preview.png',dpi=120)
    plt.close(fig)
    for r in results:
        fig,axs=plt.subplots(3,1,figsize=(7,13.8),gridspec_kw={'height_ratios':[1.1,1,1]})
        fig.subplots_adjust(left=.19,right=.96,bottom=.13,top=.94,hspace=.42)
        nomogram(axs[0],r,'A');calibration(axs[1],r,'B');dca(axs[2],r,'C')
        fig.savefig(OUT/f'{r["gse"]}_nomogram_calibration_DCA.pdf')
        fig.savefig(OUT/f'{r["gse"]}_nomogram_calibration_DCA.png',dpi=300)
        plt.close(fig)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--bootstrap',type=int,default=1000)
    parser.add_argument('--redraw-only',action='store_true')
    args=parser.parse_args()
    results=[]
    for i,(gse,disease) in enumerate(COHORTS):
        if args.redraw_only:
            model=json.loads((OUT/f'{gse}_model.json').read_text())
            ca=pd.read_csv(OUT/f'{gse}_calibration_values.csv');nb=pd.read_csv(OUT/f'{gse}_DCA_values.csv')
            r={'gse':gse,'disease':disease,'beta':np.r_[model['intercept'],model['coefficients']],
               'cut':np.array(model['median_cutoffs']),'metrics':model['bootstrap'],
               'grid':ca.predicted_probability.values,'app_cal':ca.apparent.values,'corr_cal':ca.bias_corrected.values,
               'thresholds':nb.threshold.values,'app_nb':nb.nomogram_apparent.values,'corr_nb':nb.nomogram_bias_corrected.values}
        else:
            r=fit_cohort(gse,disease,args.bootstrap,20261203+i)
        results.append(r)
    pd.DataFrame([r['metrics'] for r in results]).to_csv(OUT/'model_performance_summary.csv',index=False)
    with pd.ExcelWriter(OUT/'UC_MS_nomogram_results.xlsx',engine='openpyxl') as writer:
        pd.DataFrame([r['metrics'] for r in results]).to_excel(writer,sheet_name='performance',index=False)
        for gse,disease in COHORTS:
            for suffix,tab in [('cutoffs_coefficients_points','cutoffs'),('six_gene_patient_input','input'),
                               ('all_sample_mapping','sample_mapping'),('probe_audit','probes'),
                               ('calibration_values','calibration'),('DCA_values','DCA'),
                               ('fitted_predictions','predictions')]:
                pd.read_csv(OUT/f'{gse}_{suffix}.csv').to_excel(writer,sheet_name=f'{disease}_{tab}',index=False)
    export_figures(results)
    import importlib.metadata
    versions={p:importlib.metadata.version(p) for p in ['numpy','pandas','scipy','scikit-learn','statsmodels','matplotlib','pillow','openpyxl']}
    (ROOT/'requirements.txt').write_text('\n'.join(k+'=='+v for k,v in versions.items())+'\n')
    (OUT/'runtime_versions.json').write_text(json.dumps({'python':sys.version,**versions},indent=2))

if __name__=='__main__':main()
