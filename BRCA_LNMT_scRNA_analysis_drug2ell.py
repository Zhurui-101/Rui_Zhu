#1. load packages
import os
import scanpy as sc
import drug2cell as d2c
import blitzgsea as blitz
import pandas as pd
import numpy as np

from matplotlib.pyplot import rc_context
from more_itertools.recipes import factor

#2. load sc_datasets
#currentdir = os.getcwd()
# 设置新的工作目录
new_dir = ".\data"
os.chdir(new_dir)

sce_mac = sc.read_h5ad('sce_mac.h5ad')
#print(sce_mac)

# pre_processing
sc.settings.set_figure_params(dpi=300)
sc.settings.verbosity = 1
sc.logging.print_header() #加载目前环境版本、软件包等

# int32 -> categories
sce_mac.obs['subtype'] = sce_mac.obs['subtype'].astype('category')
#
sce_mac.obs['subtype'] =sce_mac.obs['subtype'].cat.rename_categories({0:'M1',1:'Mixed',2:'M2'})

sce_mac.obs['seurat_clusters'] = sce_mac.obs['seurat_clusters'].astype('category')


sc.settings.figdir = new_dir
# with rc_context({'figure.figsize':(3,3)}):
#     sc.pl.umap(sce_mac,
#                color = ['seurat_clusters','subtype'],
#                s = 2,
#                frameon = False,
#                show = False,
#                save = 'mac.pdf')

# 3. drug2cell
d2c.score(sce_mac,use_raw=True)

#4. search for drugs for specific celltypes
pval=0.05
logfc=0.25
# 比较各种药物靶基因在不同细胞亚群中的表达量 -> 筛选出作用于特定细胞类型的药物
sc.tl.rank_genes_groups(sce_mac.uns['drug2cell'],
                        method='wilcoxon',
                        groupby='subtype', #celltypes
                        pts=True, #计算每个基因在每组中的表达比例（percent expressed）
                        use_raw=False)
# 对上述结果画点图
sc.pl.rank_genes_groups_matrixplot(sce_mac.uns['drug2cell'],
                                swap_axes=True,cmap='Reds',
                                standard_scale='var', #normalization
                                dendrogram=False, #不对细胞类型进行聚类
                                save='test_matrixplot.pdf')

sc.pl.umap(sce_mac.uns['drug2cell'],color=['CHEMBL3989973|PEXIDARTINIB HYDROCHLORIDE',
        'CHEMBL3813873|PEXIDARTINIB', 'CHEMBL1567|SUNITINIB MALATE',
        'CHEMBL1201733|PAZOPANIB HYDROCHLORIDE'],ncols=2,
           color_map='Reds',save='m2_top4.pdf')

dfs={}
for anno in sce_mac.obs['subtype'].unique():
    dfs[anno]=sc.get.rank_genes_groups_df(sce_mac.uns['drug2cell'],
                                          group=anno,
                                          pval_cutoff=pval,
                                          log2fc_min=logfc).set_index('names')
tmp=dfs['M2'].copy()
# 排序
tmp=tmp.sort_values(by='scores', ascending=False)
# 对列重命名：columns={'old_name1': 'new_name1', 'old_name2': 'new_name2'})
# tmp=tmp.rename(columns={'pct_nz_group':'nz'},
#                inplace=False) #inplace=T->在原标签上进行修改

pct_group=0.7
pct_ref=0.7

for anno in ['M2']:
    dfs[anno]=dfs[anno][dfs[anno]['pct_nz_group']>=pct_group]
    dfs[anno]=dfs[anno][dfs[anno]['pct_nz_reference']<=pct_ref]
#num of drugs:130 -> 4
dfs['M1']=dfs['M1'].sort_values(by='scores', ascending=False)
dfs['Mixed']=dfs['Mixed'].sort_values(by='scores', ascending=False)
dfs['M2']=dfs['M2'].sort_values(by='scores', ascending=False)

df_int=dfs['M2'].copy()
df_int=df_int[['scores','logfoldchanges','pvals_adj']]
df_int.columns=['drug_score','log2fc','p_adj'] #修改列名

# save as csv
df_int.to_csv('M2_drug2cell.csv',index=True)
dfs['M2'].to_csv('M2_int.csv',index=True)