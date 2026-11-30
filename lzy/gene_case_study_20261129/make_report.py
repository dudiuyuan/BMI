"""Rebuild static figures and the Chinese report from audited analysis outputs."""
from pathlib import Path
import os,json,csv,sys,platform
ROOT=Path(__file__).resolve().parent
os.environ['MPLCONFIGDIR']=str(ROOT/'.mplconfig')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'savefig.dpi':180})
F=ROOT/'figures';F.mkdir(exist_ok=True)
z=np.load(ROOT/'plot_data.npz');m=json.loads((ROOT/'plot_metadata.json').read_text(encoding='utf-8'))
s=json.loads((ROOT/'summary.json').read_text(encoding='utf-8'))
def rows(name):
    with (ROOT/'tables'/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
cases=rows('case_correlations.csv');tops=rows('top3_nearest.csv')
ix={g:i for i,g in enumerate(m['ids'])};ex={g:i for i,g in enumerate(m['external_ids'])}
sym=lambda g:m['symbols'].get(g,g)
def save(fig,name):
    fig.savefig(F/(name+'.png'),bbox_inches='tight',facecolor='white');fig.savefig(F/(name+'.pdf'),bbox_inches='tight');plt.close(fig)

# Split by source so the 5 panels remain legible in a landscape PDF.
for key,name,subtitle in [('raw','Archived_DTW_Nearest_Genes','GEO published log10 ratios'),('X','Archived_DTW_Nearest_Genes_Centered','Mean-centered input used by DTW')]:
    fig,axs=plt.subplots(2,3,figsize=(14,7),layout='constrained');axs=axs.ravel()
    for c,ax in enumerate(axs[:5]):
        gs=[m['medoids'][c]]+m['top3'][c]
        for j,g in enumerate(gs):ax.plot(z['times'],z[key][ix[g]],'-o',ms=3,lw=2 if j==0 else 1.2,color=['#182b49','#0072b2','#d55e00','#009e73'][j],label=sym(g)+(' (medoid)' if j==0 else f' (rank {j})'))
        if c==1:ax.axvspan(7,13,color='#f5d3d1',zorder=-1)
        ax.set(title=f'C{c} | n={int((z["labels"]==c).sum())}',xlabel='Time (min)',ylabel='log10 ratio' if key=='raw' else 'Centered log10 ratio');ax.legend(fontsize=8);ax.grid(alpha=.2)
    axs[5].axis('off');axs[5].text(.03,.8,subtitle+'\n\nNearest = smallest DTW distance to medoid.\nNot necessarily highest Pearson r.\n\nPublished ratios are processed measurements,\nnot raw fluorescence intensities.\nC1: 10 min highlighted.',va='top',linespacing=1.8)
    fig.suptitle('Archived standard DTW | medoid + three nearest genes',fontsize=16);save(fig,name)

cols=['r_GSE3635','r_GSE3635_no_t10','r_GSE4987_run01','r_GSE4987_run01_no105','r_GSE4987_run02','r_GSE4987_run02_no105']
arr=np.array([[float(r[k]) for k in cols] for r in cases]);names=[r['symbol_a']+' / '+r['symbol_b'] for r in cases]
fig,ax=plt.subplots(figsize=(12,5.6),layout='constrained');im=ax.imshow(arr,cmap='RdBu_r',vmin=-1,vmax=1,aspect='auto')
ax.set_xticks(range(6),['3635\nall 13','3635\nno 10 min','4987 run01\nall 25','4987 run01\nno 105 min','4987 run02\nall 25','4987 run02\nno 105 min']);ax.set_yticks(range(6),names)
for i in range(6):
    for j in range(6):ax.text(j,i,f'{arr[i,j]:.3f}',ha='center',va='center',color='white' if abs(arr[i,j])>.65 else '#142334')
fig.colorbar(im,ax=ax,label='Pearson r');ax.set_title('Selected gene-pair expression correlations\nGSE4987 runs are dye-swap technical replicates',pad=16);save(fig,'Case_Correlation_Heatmap')

# Pair trajectories on their native time grids; omit paper-flagged 105 min in external panels.
for ci,((a,b),r) in enumerate(zip(m['case_ids'],cases)):
    fig,axs=plt.subplots(1,3,figsize=(14,3.8),layout='constrained')
    for j,ax in enumerate(axs):
        if j==0:t=z['times'];xx=[z['raw'][ix[g]] for g in [a,b]];title='GSE3635 | all 13';rr=r['r_GSE3635']
        else:
            sl=slice((j-1)*25,j*25);tt=z['external_times'][sl];keep=tt!=105;t=tt[keep]
            xx=[z['external'][ex[g],sl][keep] for g in [a,b]];title=f'GSE4987 run0{j} | no 105 min';rr=r[f'r_GSE4987_run0{j}_no105']
        for g,x,color in zip([a,b],xx,['#0072b2','#d55e00']):ax.plot(t,x,'-o',ms=3,color=color,label=sym(g))
        ax.set(title=title+f'\nr = {float(rr):.3f}',xlabel='Time (min)',ylabel='Published log ratio');ax.legend();ax.grid(alpha=.2)
    fig.suptitle(f'C{r["cluster_a"]}: {sym(a)} / {sym(b)} | DTW ranks {r["rank_a"]}, {r["rank_b"]}',fontsize=14);save(fig,'Pair_'+sym(a)+'_'+sym(b))

fig,axs=plt.subplots(1,2,figsize=(13,4.8),layout='constrained')
cap=np.array([[(z['raw'][z['labels']==c,j]==2).mean() for j in range(13)] for c in range(5)])
im=axs[0].imshow(cap,vmin=0,vmax=1,cmap='YlOrRd',aspect='auto');axs[0].set_xticks(range(13),[int(t) for t in z['times']],rotation=45);axs[0].set_yticks(range(5),[f'C{c}' for c in range(5)]);axs[0].set(title='Fraction exactly +2.000 at each time',xlabel='Time (min)');fig.colorbar(im,ax=axs[0],label='Fraction of cluster genes')
cc=rows('plus2_by_cluster.csv');p=np.array([float(r['fraction_any']) for r in cc]);axs[1].bar(range(5),p,color=['#6485a3','#cc4a44','#6485a3','#6485a3','#6485a3']);axs[1].set(ylim=(0,1.12),xticks=range(5),xticklabels=[f'C{c}' for c in range(5)],ylabel='Fraction',title='Genes with at least one published +2.000')
for c,r in enumerate(cc):axs[1].text(c,p[c]+.025,f'{r["any_plus2"]}/{r["size"]}\n{p[c]:.1%}',ha='center',fontsize=9)
save(fig,'Published_Boundary_By_Cluster')

fig,axs=plt.subplots(1,3,figsize=(14,4),layout='constrained');a,b=m['case_ids'][3];xx=z['raw'][ix[a]];yy=z['raw'][ix[b]];mask=z['times']!=10
axs[0].scatter(xx[mask],yy[mask],color='#547b9a');axs[0].scatter(xx[~mask],yy[~mask],color='#d64c40',s=70,label='10 min');axs[0].legend();axs[0].set(xlabel='STM1 published log10 ratio',ylabel='RPL27B published log10 ratio',title='r(all) = 0.994\nr(no 10 min) = -0.208')
loo=rows('leave_one_time_out.csv');rr=[r for r in loo if r['pair']=='STM1–RPL27B']
timekey=next(k for k in rr[0] if 'time' in k);rkey=next(k for k in rr[0] if k.startswith('r_') or k=='r')
axs[1].plot([float(r[timekey]) for r in rr],[float(r[rkey]) for r in rr],'-o');axs[1].axhline(0,color='grey',lw=.7);axs[1].set(xlabel='Omitted time (min)',ylabel='Pearson r after omission',title='STM1 / RPL27B\nLeave one time point out')
for key,label,color in [('C1_pair_r','All 13','#547b9a'),('C1_pair_drop','No 10 min','#d55e00')]:axs[2].hist(z[key],bins=np.linspace(-1,1,41),histtype='step',lw=2,density=True,label=label,color=color)
axs[2].set(xlabel='Pairwise Pearson r',ylabel='Density',title='All 10,153 pairs within old C1\nMedian: 0.126 -> 0.062');axs[2].legend();save(fig,'C1_Single_Timepoint_Sensitivity')

fig,axs=plt.subplots(1,2,figsize=(12,5),layout='constrained');qc=rows('raw_QC_group_summary.csv');keys=['denominator_nonpositive','negative_flags','both_channels_zero_saturation'];labs=['Background-corrected\n532 channel <= 0','Raw GenePix\nnegative Flags','Both channels\n0% saturated spots']
for j,r in enumerate(qc):axs[0].bar(np.arange(3)+(j-.5)*.35,[int(r[k])/int(r['spots']) for k in keys],width=.35,label=f'{r["group"]} (spots={r["spots"]})',color=['#d55e00','#547b9a'][j])
axs[0].set(xticks=range(3),xticklabels=labs,ylim=(0,1.15),ylabel='Fraction of raw spots',title='GSM81065 / 10 min raw GenePix QC');axs[0].legend(fontsize=8)
axs[1].axis('off');axs[1].text(.02,.93,'Three distinct layers\n\n1. Published matrix: +2.000\n2. SOFT: Ratio = 100 at those rows\n3. Raw spots: low reference signal / QC flags\n\n119 matched spots: 69 have corrected 532 <= 0;\n113 have negative raw Flags; all have 0% saturation.\n\nThis does not identify the exact processing step\nthat produced the published boundary.\nDo not call it fluorescence saturation.',va='top',linespacing=1.65)
save(fig,'Raw_GenePix_QC')

fig,ax=plt.subplots(figsize=(9,5.8),layout='constrained');C=z['confusion'];im=ax.imshow(C/C.sum(axis=1,keepdims=True),cmap='Blues',vmin=0,vmax=1)
for i in range(5):
    for j in range(5):ax.text(j,i,f'{C[i,j]}\n{C[i,j]/C[i].sum():.1%}',ha='center',va='center',color='white' if C[i,j]/C[i].sum()>.55 else '#1b2d42')
ax.set_xticks(range(5),[f'N{j}\n{v}' for j,v in enumerate(s['new_medoid_symbols'])]);ax.set_yticks(range(5),[f'Old C{i}' for i in range(5)]);ax.set(xlabel='Recomputed clusters after dropping 10 min',ylabel='Archived cluster',title=f'All 6,214 genes reclustered | K=5, seed=42, n_init=5\nARI = {s["reclustering_ARI"]:.3f}; globally matched retention = {s["matched_cluster_retention"]:.1%}');fig.colorbar(im,ax=ax,label='Fraction of old cluster');save(fig,'Reclustering_Overlap_No10')

def mdtable(headers,data):return '\n'.join(['| '+' | '.join(headers)+' |','| '+' | '.join(['---']*len(headers))+' |']+['| '+' | '.join(map(str,r))+' |' for r in data])
cluster_table=mdtable(['Archived cluster','Medoid','Three nearest DTW neighbors (ordered)'],[[f'C{c}',sym(m['medoids'][c]),', '.join(sym(g) for g in m['top3'][c])] for c in range(5)])
corr_table=mdtable(['Gene pair','3635: all 13','3635: no 10 min','4987 run01: no 105','4987 run02: no 105'],[[r['symbol_a']+' / '+r['symbol_b']]+[f'{float(r[k]):.3f}' for k in ['r_GSE3635','r_GSE3635_no_t10','r_GSE4987_run01_no105','r_GSE4987_run02_no105']] for r in cases])
report=(ROOT/'case_report_template.md').read_text(encoding='utf-8')
report=report.replace('$CLUSTER_TABLE$',cluster_table).replace('$CORRELATION_TABLE$',corr_table)
report=report.replace('$ARI$',f'{s["reclustering_ARI"]:.3f}').replace('$RETENTION$',f'{s["matched_cluster_retention"]:.1%}')
(ROOT/'gene_cases_and_boundary_diagnostics.md').write_text(report,encoding='utf-8')
import scipy,numba,sklearn
(ROOT/'environment.json').write_text(json.dumps(dict(python=sys.version,platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__,numba=numba.__version__,sklearn=sklearn.__version__,matplotlib=matplotlib.__version__),indent=2),encoding='utf-8')
print(f'Report and {len(list(F.glob("*.png")))} figures written to {ROOT}',flush=True)
