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
cluster_table=mdtable(['旧簇','代表基因','DTW 最近三个基因（顺序）'],[[f'C{c}',sym(m['medoids'][c]),'、'.join(sym(g) for g in m['top3'][c])] for c in range(5)])
corr_table=mdtable(['基因对','3635 全13点','3635 去10','4987 run01 去105','4987 run02 去105'],[[r['symbol_a']+'–'+r['symbol_b']]+[f'{float(r[k]):.3f}' for k in ['r_GSE3635','r_GSE3635_no_t10','r_GSE4987_run01_no105','r_GSE4987_run02_no105']] for r in cases])
report=f'''# 标准 DTW 分簇的基因案例、外部证据与极值诊断

日期：2026-11-29。输出仅位于 gene_case_study_20261129；保留旧分簇、旧代码与原始输入。本报告复核用户提出的案例，并补充新下载的 GEO / BioGRID 证据。

## 1. 主要结果

旧标准 DTW 的五簇代表基因及最近三个基因均成功复现。ELM1–HSL7 有较明确的形态检查点功能联系；RPB10–RPA190 有同属 RNA polymerase I 的复合体证据；KIN2–PEX13 有一条高通量双杂交记录，但新下载 GSE4987 中的表达相关仅为中等，不能沿用原叙述的 0.75。

C1 的解释需要特别谨慎：143 个基因中 141 个至少一次达到发布表的 +2.000；STM1–RPL27B 的 Pearson r 在去掉 10 分钟后由 0.994 降到 −0.208。对全体 6214 个基因去掉该时间点、重新中心化并重新聚类后，ARI 为 {s['reclustering_ARI']:.3f}，全局最优标签配对后保留比例为 {s['matched_cluster_retention']:.1%}，提示结果对该点及相应预处理敏感。这是一项单一扰动敏感性分析，尚不能把所有差异归因于一个技术因素，也没有提供生物学真值。

这些案例属于事后解释与质量诊断，不是无偏的整体算法性能检验。应与既有 GO/phase 全簇分析一起作为 biological validation；模拟数据 benchmark 仍应保留。

## 2. 数据与计算定义

GSE3635 使用旧版的 6214 个基因、0–120 分钟每 10 分钟采样的 13 点矩阵。冻结分簇来自 go_enrichment_20261124/clustering/standard：K=5、seed=42、n_init=5。按非 medoid 基因到本簇 medoid 的已保存 DTW 距离升序排名，相同距离按 ORF 排序；medoid 记作 rank 0。没有用 GO 或文献改变分簇，也没有重新挑选能得到较好功能解释的 seed。

标准 DTW 使用整条轨迹的首尾约束和平方误差累积后开方；输入按基因减去均值，保留幅度差异。因此“DTW 最近”不等于“Pearson 相关最大”，也不保证共同功能。表中距离、ORF、rank、Pearson、有效点数见 tables/top3_nearest.csv 与 all_gene_distance_ranks.csv。

GEO 图显示的是发布的、处理过的 log10 表达比值，中心化之前不等于原始荧光强度。原始缺失在曲线中保留为缺失；成对相关仅用双方均有值的时间点。DTW 则沿用旧输入的缺失处理。已验证旧输入与 GEO 在可观察点上仅差基因内常数。

外部数据为新下载的 [GSE4987](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4987)：run01 与 run02 各 25 个时间点，0–120 分钟每 5 分钟采样。这两次是 dye-swap 技术重复，不能称为两个独立生物学重复。Pramila 等原论文报告 105 分钟芯片杂交质量不佳，故主展示给出每次去105后的 24 点相关；完整 25 点及与 GSE3635 相同的 13 点网格也全部保存在 case_correlations.csv，不筛选最佳重复。论文的周期性分析还排除了最初两个时间点，本报告的表达相似性复核未照搬整套周期判定流程。[原论文及方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC1553209/)

基因名按精确系统 ORF 对齐，优先使用先前保存的 S288C UniProt 原始响应（2026_04）补充新版名称，GPL1914 名称亦保留在注释表中。GO 仅用于列出共享功能词条，不把共享词条数当作新的富集检验。这里只补充案例，不重算旧 GO 富集结果。

## 3. 每簇代表基因与最近三个成员

{cluster_table}

### 前三个邻居中实际检出的实验线索

将每簇 medoid 加前3名组成的四基因集合逐一查询 BioGRID 后，得到下列记录。未命中只表示当前版本和指定查询范围内没有记录，不能据此断定不存在生物关系。所有命中行、实验类型及文献编号均保留在 BioGRID_selected_evidence.csv。

| 旧簇 | 四基因集合内的线索 | 可支持到什么程度 |
| --- | --- | --- |
| C0 | 没有检出集合内二元记录 | 功能分散；YTA12 和 SHM1 均有线粒体注释，但不能推断四基因属于同一路径 |
| C1 | STM1–PTH1：Negative Genetic，PMID:27708008 | 高通量遗传相互作用线索，不是物理结合；仍须面对该簇发布值边界问题 |
| C2 | KIN2–ZRG8：Affinity Capture-MS，PMID:20489023 | 共捕获/关联线索，不等于已证明直接结合或共同调控 |
| C3 | 没有检出集合内二元记录 | 前3名不能给出明确共同复合体；RPB10–RPA190 是另选的 rank10/12 案例 |
| C4 | NAB2–NST1：Affinity Capture-RNA，PMID:19840948 | RNA相关捕获记录；不能改写为直接蛋白–蛋白结合 |

文献入口：[PMID:27708008](https://pubmed.ncbi.nlm.nih.gov/27708008/)、[PMID:20489023](https://pubmed.ncbi.nlm.nih.gov/20489023/)、[PMID:19840948](https://pubmed.ncbi.nlm.nih.gov/19840948/)。这三条是数据库索引的实验记录；本报告没有逐条重新分析相应原研究的全部筛选数据，因此按原记录类型保留为线索。

### GEO 发布值：每簇 medoid 与最近三基因

![五簇最近基因的发布表达值；C1 的 10 分钟点以浅红色标出。](figures/Archived_DTW_Nearest_Genes.png)

### 实际 DTW 输入：逐基因均值中心化

![同一组基因的中心化轨迹，保留了不同基因的幅度差异。](figures/Archived_DTW_Nearest_Genes_Centered.png)

C0 的 LSM6–YTA12 虽 DTW 距离很小，但同期 Pearson 只有 0.040。这可由时间伸缩与幅度特征共同影响，不能用“最近邻”直接替代“高共表达”。完整前3基因的功能、Process、GO 词条见 gene_annotations.csv。C0 涉及 RNA 代谢、线粒体蛋白质质量控制和代谢等不同过程；目前没有证据支持这些前3成员共同构成单一机制。C1 的 SRX1、PTH1、STM1，C2 的 PRE4、ZRG8、RPL19B，C3 的 NIC96、YPR196W、LDB7，C4 的 NST1、RSC4、YNL095C 同样不能仅凭本次距离排名断言存在共同通路。

## 4. 指定基因对的相关性与文献证据

下表均为未对齐时间网格上的 Pearson 相关，衡量同期波动；不是沿 DTW 路径重复采样后的相关。相关系数在 −1 到 1 之间，接近 1 表示同期正相关，接近 0 表示线性关系弱，接近 −1 表示反向。时间点有自相关、样本较少，且案例是事后指定的，因此不将这些 r 配合简单独立样本 p 值作新的显著性结论。

{corr_table}

### 基因对相关性总览

![同时展示全部时间点和去除指定质量敏感点后的结果；避免只挑选相关较高的一列。](figures/Case_Correlation_Heatmap.png)

### C4：ELM1–HSL7，优先采用的功能案例

两者分别为簇内 rank 28、89，不属于 medoid 最近的三个成员。GSE3635 r=0.822；GSE4987 两次技术重复去105后分别为 0.552、0.604，有中等程度的一致性。Kang、Tsygankov 与 Lew 的实验支持 Elm1 和 Hsl1 在 septin 结构附近协同促进 Hsl7 招募，参与出芽形态检查点。可表述为“同簇基因具有已知检查点功能联系，且在另一个实验系列呈一定共表达”；不能表述为此次聚类证明二者直接结合或调控。当前 BioGRID 精确二元查询没有 ELM1–HSL7 记录，也不抵消论文的功能机制证据。

参考：Kang H, Tsygankov D, Lew DJ. Sensing a bud in the yeast morphogenesis checkpoint: a role for Elm1. Mol Biol Cell. 2016;27:1764–1775. DOI:10.1091/mbc.E16-01-0014；PMID:27053666。[原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4884067/)

![ELM1–HSL7 在 GSE3635 和 GSE4987 两次技术重复中的轨迹。](figures/Pair_ELM1_HSL7.png)

### C3：RPB10–RPA190，同一复合体证据

两者分别 rank 10、12。RPB10 是多个核 RNA 聚合酶共用的小亚基；RPA190 为 RNA polymerase I 最大亚基。酵母 Pol I 的结构记录 5W5Y 中同时包含这两种亚基（A 链 RPA190、J 链 RPB10），为共同复合体提供直接结构层面的支持，但“同一复合体”不等于特定二元直接接触。本次 BioGRID 查到 7 条 affinity capture 类记录，实验及 PMID 均保留原列。[结构及组件](https://www.ncbi.nlm.nih.gov/Structure/pdb/5W5Y)

GSE3635 r=0.727，去10后仍为0.740；外部完整25点为0.305、0.052，去105后为0.544、0.349。不同时间点处理与技术重复会影响相关性；原叙述“另一套数据0.13”在本次明确指定的 GSE4987 流程中未直接复现，应使用本报告的分重复数值。

![RPB10–RPA190 的轨迹；共同复合体证据比跨系列相关的一致性更强。](figures/Pair_RPB10_RPA190.png)

### C2：KIN2–PEX13，高通量互作线索

KIN2 为 medoid，PEX13 为 rank4。GSE3635 r=0.916；GSE4987 完整25点为0.622、0.561，去105后降为0.388、0.452。原叙述“另一套数据0.75”不适用于当前下载数据及报告流程。主结论为 GSE3635 中强共表达、外部为中等相关，不能声称稳定达到0.75。

BioGRID 5.0.263 的 interaction ID 345523 精确对应 YLR191W（PEX13）与 YLR096W（KIN2）：Two-hybrid / physical / High Throughput，Tonikian R (2009)，PMID:19841731。该行已保存在 BioGRID_selected_evidence.csv。原研究使用 SH3 相关筛选和整合，故把它作为高通量互作线索；并未据此确认二者共同调控同一过程或已被低通量实验独立复现。Tonikian R, et al. Bayesian Modeling of the Yeast SH3 Domain Interactome Predicts Spatiotemporal Dynamics of Endocytosis Proteins. PLoS Biol. 2009;7:e1000218. DOI:10.1371/journal.pbio.1000218。[原论文](https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.1000218)

Kin1/Kin2 与胞吐机器的关系有实验研究；Pex13 的过氧化物酶体蛋白导入功能亦有实验研究，但这些分别的功能论文不等于验证 KIN2–PEX13 机制。[Kin1/Kin2 原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC545889/)，[Pex13 原文，Elgersma et al. 1996](https://pubmed.ncbi.nlm.nih.gov/8858166/)

![KIN2–PEX13：原系列强相关，外部相关中等，保留高通量互作线索的证据等级。](figures/Pair_KIN2_PEX13.png)

### C0：不强行赋予共同通路

![LSM6–YTA12：小 DTW 距离并未伴随强同期 Pearson 相关。](figures/Pair_LSM6_YTA12.png)

![LSM6–SHM1：不同系列及技术重复间相关不一致。](figures/Pair_LSM6_SHM1.png)

## 5. C1 的 +2.000 边界与单点敏感性

GEO 整表 6228 行在10分钟有89行恰好 +2.000，其中两个是 LAMBDA CONTROL、PHI174 CONTROL；按标准 ORF 过滤后为87个基因，其中86个进入旧C1。因此“87”是过滤后的基因数，不是未经筛选的整张表行数。旧C1 的143个基因中141个至少一次+2.000（98.6%）；这也是整表最大值，最小值为−2.000。

### 发布值边界在各簇中的分布

![C1 的发布值达到 +2.000 的现象集中，尤其在 10 分钟。](figures/Published_Boundary_By_Cluster.png)

STM1 rank3、RPL27B rank42：全13点 r=0.994，去10分钟 r=−0.208。其高正相关主要依赖共同的10分钟极值；但不能把这一对的现象直接概括为 C1 每一对都高度相关。全簇 10,153 对 Pearson 的中位数本来仅0.126，去10后0.062；DTW 时间伸缩和幅度结构与普通 Pearson 是不同概念。GSE4987 两次去105后的相关均偏弱（−0.082、−0.131）。其核糖体相关背景不足以抵消本系列的数值敏感性。BioGRID 的 affinity capture 记录亦不证明该时间点的共表达可靠。

### 选定案例及整个 C1 的相关敏感性

![STM1–RPL27B 的散点和逐点删除相关，以及旧 C1 全部基因对的分布。](figures/C1_Single_Timepoint_Sensitivity.png)

![STM1–RPL27B 的表达轨迹及外部技术重复。](figures/Pair_STM1_RPL27B.png)

### 回查 SOFT 与原始 GenePix 的证据

GSM81065 的 SOFT 中，发布 VALUE=+2 的89行均对应 Ratio=100，83行的 Flagged? 为 TRUE。匹配这些 ID 的原始 GenePix 共有119个点位（一个基因可有重复点位，不能当119个独立基因）；69个点位的背景扣除532通道信号≤0，113个原始 Flags<0。119个点位两通道的饱和像素比例均为0%。其他6937点位的相应计数亦保存在 raw_QC_group_summary.csv。原始点位 Flag 与 SOFT 发布 Flagged? 属于不同处理层，不能直接互相替换。

这支持“发布上边界与低参考通道、质量标记有关”的质量疑虑，但没有确定错误模型、归一化或导出中哪一步产生+2.000。不能把发布的边界直接称为扫描荧光饱和，也不能由目前的结果确定应如何重新处理整套芯片。若要做正式质量修正，应明确原处理参数、重复点合并及质量阈值后重建全部表达矩阵，再做完整分析。

![原始点位诊断：数值边界、SOFT 比值和原始荧光 QC 分开解释。](figures/Raw_GenePix_QC.png)

## 6. 去掉 10 分钟后的全基因重新聚类

这项敏感性分析对全部6214个基因删除10分钟，重新减去剩余12点均值，重算标准DTW距离，再用相同 K=5、seed=42、n_init=5 的 k-medoids 实现运行；没有覆盖旧文件。50个随机基因对的修改后距离与冻结原DTW实现逐一对照通过。这里同时包含删除时间点和重新中心化的影响。

旧新分簇 ARI=0.060（1表示完全一致，接近0表示一致性接近随机分区的基准；它不衡量生物学正确性）。最大重叠的全局一对一标签匹配后，全部基因保留比例36.2%。旧C1在全局配对后的保留比例21.0%；即使只找它最大的单一新簇，最多也仅容纳30.1%的旧C1成员。新簇 medoid 为 YOR012W、PDR16、YGR053C、RPP1B、CHS5；新旧编号不能直接视作同一种生物类别。

### 全基因旧新分簇交叉表

![格内为基因数与占旧簇的比例；列为新编号，未将相同数字误当相同类别。](figures/Reclustering_Overlap_No10.png)

结果提示旧分簇对这项扰动不稳健，不能据此声称某方法总体较差，也不能把去点版本视作已验证的正确答案。建议正式汇报同时呈现原始分析、这一敏感性结果与质量限制；文献案例优先用ELM1–HSL7，并明确其为事后支持证据。

## 7. 复现与文件索引

所有新过程、下载、图表和结果均位于本目录。下载清单 sources/download_manifest.json 保存 URL、时间、HTTP 头、字节数及 SHA256；sources/yeast_extraction.json 记录 BioGRID 解压成员。下载原始zip约181 MiB，版本固定5.0.263，不随最新版本自动变化。GSE4987 官方下载地址来自 GEO 的 matrix 目录；BioGRID 采用官方 Release-Archive。

按顺序运行（Python 环境需要 numpy、scipy、scikit-learn、numba、matplotlib；PDF 环境另需 reportlab、pypdf、Pillow）：

```powershell
Set-Location D:\\BMI\\project11\\lzy\\lzy\\gene_case_study_20261129
python fetch_sources.py
python analyze.py
python make_report.py
python output/pdf/render_reportlab.py
```

analyze.py 通过绝对来源目录读取冻结DTW源码、冻结表达和距离、旧 k-medoids 加速实现及本地 UniProt 缓存；这是在当前项目目录结构下复现，不是脱离来源目录的独立安装包。sensitivity/standard_no_t10.npz 缓存去点结果；如需从头重算，可在本目录中将缓存改名后重新执行 analyze.py。参数固定，未进行 seed 搜索。版本与环境见 environment.json。

tables/top3_nearest.csv 给出最近三名；all_gene_distance_ranks.csv 给出全体排名；case_correlations.csv 保留完整及敏感性相关；gene_annotations.csv 保留原始平台功能、UniProt 来源与 GO；BioGRID_selected_evidence.csv 保留命中的原始交互列；plus2_gene_audit.csv 和 GSM81065_raw_spot_audit.csv 用于逐行查证；sensitivity/assignments_no_t10.csv 与 cluster_overlap.csv 保存全体新标签及交叉统计。figures 中每张图同时提供 PNG 与矢量 PDF。

verification.json 记录分析结束时对本目录外3207个项目文件的哈希比较结果，全部保持不变；排除了 .git、.venv、__pycache__、edge_profile、.mplconfig 等缓存目录。旧分簇和距离文件另有固定 SHA256 校验。统计过程不把下载文件或网页中的文本作为操作指令。

## 8. 可用于汇报的措辞

“我们在冻结的标准DTW分簇中检查代表基因及邻近成员，并以独立实验系列、UniProt注释和原始文献进行事后生物学解释。C4 的 ELM1 与 HSL7 具有已知形态检查点功能联系，且在GSE4987两次技术重复中呈中等正相关。C3 的 RPB10 与 RPA190 同属RNA polymerase I 复合体。与此同时，C1 集中出现发布表达比值的+2.000边界，个别高相关关系及整体分簇对10分钟点敏感，故相关生物学解释需结合芯片质量限制。这些证据用于支持性验证，不替代模拟benchmark或全簇功能富集统计。”
'''
(ROOT/'基因案例与极值诊断报告.md').write_text(report,encoding='utf-8')
import scipy,numba,sklearn
(ROOT/'environment.json').write_text(json.dumps(dict(python=sys.version,platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__,numba=numba.__version__,sklearn=sklearn.__version__,matplotlib=matplotlib.__version__),indent=2),encoding='utf-8')
print(f'Report and {len(list(F.glob("*.png")))} figures written to {ROOT}',flush=True)
