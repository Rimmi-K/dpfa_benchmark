"""Plot saved numerical results only; edit this file for figure styling."""
from pathlib import Path
import os
import shutil
os.environ.setdefault('MPLCONFIGDIR','/tmp/dpfa-layout-plots')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=next(p for p in Path(__file__).resolve().parents if (p/'DPFA').is_dir() and (p/'scripts_benchmarking').is_dir())
import audit
OUT=ROOT/'results_benchmarking/b1/changes'
DEST=OUT
ORDER=audit.ORDER
METHODS=audit.METHODS
def write(t,p):t.to_csv(p,index=False,na_rep='NA',float_format='%.17g',lineterminator='\n')
def save(t,name):write(t,OUT/name)
def plot_native(met,out):
    # Original signed method-specific coordinates; Cr_adj is background deviation.
    fig,axes=plt.subplots(2,2,figsize=(14,8.5),sharey='row')
    methods=[('DPFA','Cr',r'DPFA ($C_r$)','#0072B2'),
             ('DeltaFBA','delta_v',r'DeltaFBA ($\Delta v$)','#E69F00'),
             ('GS-DFA','FC_orientation_aligned','GS-DFA (aligned FC)','#009E73')]
    plotrows=[]
    for c,ds in enumerate(['Gerosa','Ishii']):
        x=np.arange(len(audit.ORDER[ds]));width=.24
        for j,(method,quantity,label,color) in enumerate(methods):
            t=met[met.Dataset.eq(ds)&met.Method.eq(method)&met.Metric_name.eq(quantity)].copy()
            t['Condition']=t.Contrast.str.replace('Glucose -> ','',regex=False).str.replace('RF -> ','',regex=False).str.split('_vs_').str[0]
            t=t.set_index('Condition').loc[audit.ORDER[ds]].reset_index()
            positions=x+(j-1)*width
            for r,metric in enumerate(['Spearman_rho','Direction_agreement']):
                ax=axes[r,c]
                # Missing estimates stay missing; never draw them as zero-height bars.
                valid=np.isfinite(t[metric].to_numpy(dtype=float))
                ax.bar(positions[valid],t.loc[valid,metric],width=width*.92,color=color,label=label)
                for pos,value,n,ok in zip(positions,t[metric],t.N,valid):
                    if ok:
                        ax.annotate(f'n={int(n)}',(pos,value),xytext=(0,3 if value>=0 else -3),
                                    textcoords='offset points',ha='center',
                                    va='bottom' if value>=0 else 'top',fontsize=6,rotation=90)
                    else:
                        ax.text(pos,.02,'NA',ha='center',va='bottom',fontsize=7,rotation=90)
            plotrows.append(t)
        for r in range(2):
            ax=axes[r,c]
            ax.set_xticks(x,audit.ORDER[ds],rotation=35,ha='right')
            ax.set_title(ds+' (vs '+('Glucose' if ds=='Gerosa' else 'WT_0_2')+')')
            ax.axhline(0,color='.5',lw=.7)
            ax.set_ylim((-1.05,1.22) if r==0 else (0,1.22))
            ax.set_yticks([-1,-.5,0,.5,1] if r==0 else [0,.25,.5,.75,1])
            ax.spines[['top','right']].set_visible(False)
            if c==0:ax.set_ylabel('Spearman '+r'$\rho$' if r==0 else 'Direction agreement')
    handles,labels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='upper center',ncol=3,frameon=False)
    fig.tight_layout(rect=(0,.07,1,.95),h_pad=2)
    (out/'figures').mkdir(exist_ok=True)
    for ext in ['png','svg','pdf']:
        kwargs={'metadata':{'Date':None}} if ext=='svg' else {'metadata':{'CreationDate':None,'ModDate':None}} if ext=='pdf' else {}
        fig.savefig(out/f'figures/native_metric_concordance.{ext}',dpi=350,**kwargs)
    plt.close(fig)
    write(pd.concat(plotrows,ignore_index=True),out/'figures/native_metric_concordance_grouped_data.csv')

def plot_dpfa(stats, oldmetrics, output_dir=None):
    global OUT, DEST
    if output_dir is not None: OUT=DEST=Path(output_dir)
    (DEST / 'figures').mkdir(exist_ok=True)
    plt.rcParams.update({'font.size': 10, 'svg.hashsalt': 'axis1b_native_audit_v2', 'svg.fonttype': 'none'})

    def export(fig, name):
        for ext in ['png', 'svg', 'pdf']:
            kw = {'dpi': 350} if ext=='png' else {'metadata': {'Date': None}} if ext=='svg' else {'metadata': {'CreationDate': None, 'ModDate': None}}
            fig.savefig(DEST / 'figures' / f'{name}.{ext}', **kw)
        plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(14, 8.5))
    for j, ds in enumerate(['Gerosa', 'Ishii']):
        order = ORDER[ds]
        x = np.arange(len(order))
        for i, metric in enumerate(['MAE', 'NAE']):
            ax = axes[i,j]
            for shift, quantity, color, label in [(-.18, 'C_r', '#39749b', r'Production $C_r$'),
                                                   (.18, 'C_adj', '#d79039', r'Production $C_r^{adj}$')]:
                q = stats[stats.Dataset.eq(ds) & stats.Quantity.eq(quantity)].set_index('Condition').loc[order]
                bars = ax.bar(x+shift, q[metric], width=.34, color=color, label=label)
                ax.bar_label(bars, fmt='%.2f', fontsize=8, padding=3)
            ns = stats[stats.Dataset.eq(ds) & stats.Quantity.eq('C_r')].set_index('Condition').loc[order].N
            ax.set_xticks(x, [f'{s}\nn={int(n)}' for s,n in zip(order,ns)], rotation=25, ha='right')
            ax.set_title(ds + (' (vs WT_0_2)' if ds=='Ishii' else '') + (' — same retained panel for both quantities' if i==0 else ''), fontsize=11)
            ax.set_ylabel('MAE (dimensionless); lower is better' if metric=='MAE' else 'NAE; Lower NAE is better')
            ax.set_ylim(bottom=0, top=max(1.15 if metric=='NAE' else 0., float(stats[stats.Dataset.eq(ds)][metric].max())*1.23))
            ax.spines[['top','right']].set_visible(False)
            if metric=='NAE':
                ax.axhline(1, color='black', linestyle='--', linewidth=1, label='Zero-change in score coordinates: NAE = 1')
    handles, labels = axes[1,0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', ncol=3, frameon=False, bbox_to_anchor=(.5,.04))
    fig.subplots_adjust(left=.07,right=.99,top=.90,bottom=.18,hspace=.55,wspace=.19)
    export(fig, 'dpfa_native_cr_cadj_accuracy')


def plot_errors(metrics, directory):
    quantities = [('Cr', 'DPFA · Cr'), ('Cr_adj', 'DPFA · adjusted Cr'),
                  ('delta_v', 'ΔFBA · Δv'), ('FC_orientation_aligned', 'GS-DFA · FC')]
    fig, axes = plt.subplots(2, 4, figsize=(12, 6))
    for col, (quantity, title) in enumerate(quantities):
        subset = metrics.loc[metrics.Metric_name.eq(quantity)]
        for row, metric in enumerate(['NAE', 'MAE']):
            ax = axes[row, col]
            for x, (dataset, group) in enumerate(subset.groupby('Dataset'), 1):
                values = group[metric].dropna()
                ax.boxplot(values, positions=[x], widths=.46, whis=(0, 100))
                ax.scatter(x + np.linspace(-.08, .08, len(values)), values,
                           s=20, color='#39749b', zorder=3)
            ax.set_xticks([1, 2], ['Gerosa', 'Ishii'])
            ax.set_ylabel('MAE (mmol/gDW/h)' if quantity == 'delta_v' and row else metric)
            if row == 0:
                ax.set_title(title)
                ax.axhline(1, ls='--', color='.5', lw=.8)
            ax.spines[['top','right']].set_visible(False)
    fig.tight_layout(rect=(0,.06,1,.97))
    for ext in ['png','svg','pdf']:
        fig.savefig(directory / 'figures' / f'native_errors.{ext}', dpi=250)
    plt.close(fig)


def plot_heatmap(metrics, directory):
    fig, axes = plt.subplots(2, 1, figsize=(10, 6), layout='constrained')
    for ax, (dataset, group) in zip(axes, metrics.groupby('Dataset')):
        grid = group.pivot(index='Metric_name', columns='Contrast', values='NAE')
        im = ax.imshow(grid, aspect='auto', cmap='Blues', vmin=0, vmax=metrics.NAE.max())
        ax.set_yticks(range(len(grid)), grid.index)
        ax.set_xticks(range(len(grid.columns)), [c.split(' -> ')[-1] for c in grid.columns])
        ax.set_title(dataset)
        for i, row in enumerate(grid.to_numpy()):
            for j, value in enumerate(row):
                ax.text(j, i, f'{value:.2f}', ha='center', va='center',
                        color='white' if value > .55 * metrics.NAE.max() else 'black')
    fig.colorbar(im,ax=axes,label='Native NAE')
    for ext in ['png','svg','pdf']:
        fig.savefig(directory / 'figures' / f'nae_heatmap.{ext}', dpi=250)
    plt.close(fig)


def main(output_dir=None):
    global OUT, DEST
    if output_dir is not None: OUT=DEST=Path(output_dir)
    met=pd.read_csv(OUT/'metrics_by_contrast.csv')
    stats_path=OUT/'verification_sources/dpfa_native_metrics_by_contrast.csv'
    if not stats_path.is_file():stats_path=OUT/'dpfa_diagnostics/dpfa_native_metrics_by_contrast.csv'
    stats=pd.read_csv(stats_path)
    old=None
    plot_native(met,OUT)
    plot_errors(met,OUT)
    plot_heatmap(met,OUT)
    plot_dpfa(stats,old)
    for ext in ['png','svg','pdf']:
        shutil.copyfile(OUT/'figures'/f'native_metric_concordance.{ext}',OUT/'figures'/f'main.{ext}')

if __name__=='__main__':main()
