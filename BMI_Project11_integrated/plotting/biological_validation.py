"""Render biological validation figures from the saved statistical tables."""

import csv
import json
import os
from math import log10
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / 'output'


def read_table(name):
    with (RESULTS / 'tables' / f'{name}.csv').open(encoding='utf-8-sig', newline='') as file:
        return list(csv.DictReader(file))


def figures(tables, similarity_summary, methods, k):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from textwrap import fill
    folder = RESULTS / 'figures'
    folder.mkdir(exist_ok=True)
    cluster_ticks = range(k)
    last_cluster_edge = k - .4
    for basis in ['Process_coarse','Phase']:
        records=tables[basis];terms=sorted({r['term'] for r in records})
        fig,axes=plt.subplots(len(methods),1,figsize=(max(11,len(terms)*.8),9),sharex=True,layout='constrained')
        for ax,method in zip(axes,methods):
            for r in records:
                if r['method']!=method or r['phi'] is None:continue
                x=terms.index(r['term']);y=r['cluster']
                sc=ax.scatter(x,y,s=abs(r['phi'])*1250,c=[r['phi']],cmap='RdBu_r',vmin=-1,vmax=1,edgecolors='#777777',linewidth=.35)
                if r['q_phi']<.05:ax.text(x,y,'*',ha='center',va='center',fontsize=10,color='black')
            ax.set(yticks=cluster_ticks,ylabel='Cluster',title=methods[method],xlim=(-.6,len(terms)-.4),ylim=(last_cluster_edge,-.6))
            ax.grid(alpha=.15);ax.set_axisbelow(True)
        axes[-1].set_xticks(range(len(terms)),[fill(t,22) for t in terms],rotation=45,ha='right',fontsize=8)
        fig.suptitle(f'{basis}: binary cluster membership vs annotation (phi)\nArea = |phi|; red positive / blue negative; * two-sided Fisher BH q < 0.05',fontsize=13)
        fig.colorbar(sc,ax=axes,label='Phi coefficient',shrink=.55,pad=.02)
        for v in [.1,.3,.5]:axes[0].scatter([],[],s=v*1250,c='none',edgecolors='gray',label=f'|phi|={v}')
        axes[0].legend(loc='upper left',bbox_to_anchor=(1.08,1),fontsize=8)
        fig.savefig(folder/f'{basis}_phi_balloon.png',dpi=180);fig.savefig(folder/f'{basis}_phi_balloon.svg');plt.close(fig)
        for method in methods:
            fig,ax=plt.subplots(figsize=(13,5.4))
            for r in records:
                if r['method']!=method or r['phi'] is None:continue
                x=terms.index(r['term']);y=r['cluster']
                sc=ax.scatter(x,y,s=abs(r['phi'])*1450,c=[r['phi']],cmap='RdBu_r',vmin=-1,vmax=1,edgecolors='gray',linewidth=.4)
                if r['q_phi']<.05:ax.text(x,y,'*',ha='center',va='center',fontsize=12)
            ax.set(yticks=cluster_ticks,ylabel='Expression cluster',xlim=(-1.0,len(terms)-.3),ylim=(last_cluster_edge,-.6))
            ax.set_xticks(range(len(terms)),[fill(t,17) for t in terms],rotation=40,ha='right',fontsize=8)
            ax.grid(alpha=.15);ax.set_axisbelow(True)
            fig.suptitle(f'{methods[method]}: {basis} association\nArea = |phi|; red positive, blue negative; * two-sided BH q<0.05',fontsize=12)
            fig.subplots_adjust(left=.08,right=.89,bottom=.43,top=.83)
            fig.colorbar(sc,ax=ax,label='Phi coefficient',fraction=.035,pad=.025)
            fig.savefig(folder/f'{basis}_phi_{method}.png',dpi=180);fig.savefig(folder/f'{basis}_phi_{method}.svg');plt.close(fig)
    # Keep clusters with no significant GO term on the axis.
    go=tables['GO_all']
    go_scale = max(1, max(-log10(max(row['q_enrichment'], 1e-300)) for row in go))
    for method in methods:
        selected=[]
        for c in cluster_ticks:
            hit=sorted([r for r in go if r['method']==method and r['cluster']==c and r['significant_enrichment'] and r['GO_aspect']=='biological_process'],key=lambda r:(r['q_enrichment'],r['p_enrichment']))
            for r in hit[:3]:
                if r['term'] not in selected:selected.append(r['term'])
        fig,ax=plt.subplots(figsize=(11,max(3.2,len(selected)*.5)),layout='constrained')
        if not selected:
            ax.text(.5,.5,'No significant biological-process terms',ha='center',transform=ax.transAxes)
        for r in go:
            if r['method']!=method or r['term'] not in selected:continue
            sc=ax.scatter(r['cluster'],selected.index(r['term']),s=r['a']*20,
                c=[-log10(max(r['q_enrichment'], 1e-300))],cmap='viridis',vmin=0,vmax=go_scale,
                edgecolor='black' if r['significant_enrichment'] else '#bbbbbb',linewidth=.8)
        ax.set_xticks(cluster_ticks,[f'C{c}' for c in cluster_ticks])
        ax.set(xlim=(-.6,last_cluster_edge),xlabel='Expression cluster',title=f'{methods[method]}: GO biological-process enrichment\nArea = gene hits; black outline = BH q<0.05 and hits>=3')
        names={r['term']:r['term_name'] for r in go}
        ax.set_yticks(range(len(selected)),[fill(names[t]+' '+t,65) for t in selected],fontsize=8);ax.invert_yaxis()
        ax.set_ylim(len(selected)-.65,-.65)
        if selected:fig.colorbar(sc,ax=ax,label='-log10(enrichment BH q)')
        for n in [3,10,20]:ax.scatter([],[],s=n*20,c='none',edgecolor='gray',label=f'{n} hits')
        ax.legend(fontsize=8,loc='upper left',bbox_to_anchor=(1.03,1))
        fig.savefig(folder/f'GO_BP_{method}.png',dpi=180);fig.savefig(folder/f'GO_BP_{method}.svg');plt.close(fig)
    scenarios=['Process_coarse','GO_BP','common_Process_coarse','common_GO_BP']
    fig,axes=plt.subplots(2,2,figsize=(14,9),layout='constrained')
    positions=range(len(methods))
    for ax,scenario in zip(axes.flat,scenarios):
        data=[next(r for r in similarity_summary if r['scenario']==scenario and r['method']==m) for m in methods]
        ax.bar(positions,[r['ratio_mean'] for r in data],yerr=[r['ratio_sd'] for r in data],capsize=3,color='#4477aa')
        ax.axhline(1,color='black',linestyle='--',lw=1)
        ax.set_xticks(positions,list(methods.values()),rotation=45,ha='right',fontsize=8)
        ax.set(title=scenario,ylabel='S / expected random S')
    fig.suptitle('Within-cluster shared annotation: 20 initialization seeds\nError bars = sample SD across algorithm seeds, not biological uncertainty')
    fig.savefig(folder/'seed_stability.png',dpi=180);fig.savefig(folder/'seed_stability.svg');plt.close(fig)



def main():
    run = json.loads((RESULTS / 'run.json').read_text(encoding='utf-8'))
    labels = {'standard': 'Standard DTW', 'euclidean': 'Euclidean', 'pearson': 'Pearson'}
    methods = {method: labels.get(method, record['mode']) for method, record in run['methods'].items()}
    tables = {}
    for basis in ('Process_coarse', 'Phase', 'GO_all'):
        rows = read_table(f'{basis}_all_tests')
        for row in rows:
            row['cluster'] = int(row['cluster'])
            row['phi'] = float(row['phi']) if row['phi'] else None
            row['q_phi'] = float(row['q_phi'])
            row['q_enrichment'] = float(row['q_enrichment'])
            row['p_enrichment'] = float(row['p_enrichment'])
            row['a'] = int(row['a'])
            row['significant_enrichment'] = row['significant_enrichment'] == 'True'
        tables[basis] = rows

    similarity_summary = read_table('similarity_seed_summary')
    for row in similarity_summary:
        row['ratio_mean'] = float(row['ratio_mean'])
        row['ratio_sd'] = float(row['ratio_sd'])
    os.environ.setdefault('MPLCONFIGDIR', str(RESULTS / '.mplconfig'))
    figures(tables, similarity_summary, methods, run['k'])
    print(f'Biological validation figures: {RESULTS / "figures"}')


if __name__ == '__main__':
    main()
