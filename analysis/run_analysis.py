from pathlib import Path
import json
import hashlib
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "data" / "archived"
TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"
TABLES.mkdir(parents=True, exist_ok=True)
FIGURES.mkdir(parents=True, exist_ok=True)

GENES = ["S100A9","S100A8","CDKN2A","PITX1","KRT5","KRT6A","SERPINB5","CDC20"]

manifest = pd.read_csv(ROOT / "data" / "manifest.csv")
for row in manifest.itertuples(index=False):
    path = SRC / row.file
    observed = hashlib.sha256(path.read_bytes()).hexdigest()
    if observed != row.sha256:
        raise RuntimeError(f"Checksum mismatch: {row.file}")

def bh(p):
    p=np.asarray(p,float); n=len(p); order=np.argsort(p); ranked=p[order]
    adj=np.minimum.accumulate((ranked*n/np.arange(1,n+1))[::-1])[::-1]
    out=np.empty(n); out[order]=np.minimum(adj,1); return out

# Cohort and expression summary (processed output; upstream matrix unavailable)
meta=pd.read_csv(SRC/'clinical_metadata.csv')
de=pd.read_csv(SRC/'differential_expression_full.csv')
de8=de[de.gene.isin(GENES)].copy()
de8['source_status']='processed summary; upstream sample-level matrix unavailable'

# Secondary clinical analyses: multiplicity correction across the prespecified 25-gene panel
stage=pd.read_csv(SRC/'stage_expression.csv'); stage['fdr_bh_25']=bh(stage.spearman_p)
age=pd.read_csv(SRC/'age_stratified_expression.csv'); age['fdr_bh_25']=bh(age.anova_p)

# Functional genomics
crispr=pd.read_csv(SRC/'depmap_crispr_cervical.csv')
pan=pd.read_csv(SRC/'depmap_crispr_pancancer_summary.csv').rename(columns={'Unnamed: 0':'gene'})
dep=[]
for g in GENES:
    x=crispr[g].dropna().astype(float)
    prow=pan.loc[pan.gene==g].iloc[0]
    dep.append({'gene':g,'n_cervical':len(x),'cervical_mean':x.mean(),'cervical_median':x.median(),
                'cervical_min':x.min(),'cervical_max':x.max(),'cervical_n_lt_m0_5':int((x<-.5).sum()),
                'cervical_pct_lt_m0_5':100*(x<-.5).mean(),'cervical_n_lt_m1':int((x<-1).sum()),
                'pancancer_n':int(prow.n_lines),'pancancer_mean':prow['mean'],'pancancer_median':prow['median'],
                'pancancer_pct_lt_m0_5':prow.pct_dep_lt_neg0_5,
                'selectivity_interpretation':('pan-essential/nonselective' if prow.pct_dep_lt_neg0_5>=80 else
                    'subset dependency; biomarker needed' if (x<-.5).sum()>=1 else 'no cervical dependency')})
dep=pd.DataFrame(dep)

# Pharmacogenomics: exploratory correction only within the archived restricted
# table (8 genes x 46 selected drugs). This is not correction across GDSC.
gdsc=pd.read_csv(SRC/'gdsc_correlations_priority_drugs.csv')
gdsc['fdr_bh_restricted_368']=bh(gdsc.p)
gdsc['passes_fdr_0_05']=gdsc.fdr_bh_restricted_368<.05
gdsc['effect_ge_0_2']=gdsc.rho.abs()>=.2
gdsc['robust_signal']=gdsc.passes_fdr_0_05 & gdsc.effect_ge_0_2
gdsc_sum=gdsc.groupby('gene').agg(n_tests=('p','size'),n_fdr=('passes_fdr_0_05','sum'),
                                   n_robust=('robust_signal','sum'),max_abs_rho=('rho',lambda s:s.abs().max()),
                                   min_fdr=('fdr_bh_restricted_368','min')).reset_index()

# Human-genetic records: proximal phenotype is restricted a priori
col=pd.read_csv(SRC/'ot_colocalization.csv')
trait=col.right_trait.fillna('').str.lower()
col['phenotype_class']=np.select([
    trait.str.contains('cervical cancer|cervix cancer|cervical intraepithelial|cin\\b',regex=True),
    trait.str.contains('viral warts|papilloma|hpv',regex=True),
    trait.str.contains('cancer|carcinoma|leukemia|leukaemia|neoplasm',regex=True),
    trait.str.contains('monocyte|neutrophil|lymphocyte|white blood|immune',regex=True)],
    ['cervical/CIN','HPV/wart proxy','other cancer','immune/hematologic'],default='other')
col['high_h4']=col.coloc_h4>=.8
gen=[]
for g in GENES:
    z=col[col.querySymbol==g]
    gen.append({'gene':g,'n_coloc_records':len(z),'n_high_h4':int(z.high_h4.sum()),
                'n_cervical_cin_high_h4':int(((z.phenotype_class=='cervical/CIN')&z.high_h4).sum()),
                'n_hpv_proxy_high_h4':int(((z.phenotype_class=='HPV/wart proxy')&z.high_h4).sum()),
                'max_h4':z.coloc_h4.max() if len(z) else np.nan,
                'causal_support_interpretation':'no disease-matched causal support'})
gen=pd.DataFrame(gen)

# Integrated locked matrix: descriptive domains, no composite score
matrix=(de8[['gene','log2fc','fdr','direction']].merge(gen,on='gene',how='right')
        .merge(dep,on='gene',how='left').merge(gdsc_sum,on='gene',how='left'))
matrix['transcriptomic_status']=np.where(matrix.fdr<.05,'FDR-significant in processed summary','effect-size candidate; FDR>=0.05')
matrix['functional_status']=matrix.selectivity_interpretation
matrix['pharmacogenomic_status']=np.where(matrix.n_robust>0,'exploratory association(s) in restricted 46-drug table','no moderate association in restricted table')
matrix['overall_interpretation']=matrix.gene.map({
 'CDC20':'strong nonselective essentiality; therapeutic-window concern',
 'KRT6A':'single-model dependency signal; biomarker unknown',
 'KRT5':'lineage-associated marker; dependency not demonstrated',
 'S100A8':'myeloid-context marker; tumour-cell dependency not demonstrated',
 'S100A9':'myeloid-context marker; tumour-cell dependency not demonstrated',
 'CDKN2A':'pathway/context biomarker; direct dependency not demonstrated',
 'PITX1':'association signal without selective dependency',
 'SERPINB5':'exploratory pan-cancer expression-response signal; direct dependency not demonstrated'})

for name,df in [('expression_8genes',de8),('stage_corrected',stage),('age_corrected',age),
                ('dependency_summary',dep),('gdsc_all_corrected',gdsc),('gdsc_summary',gdsc_sum),
                ('colocalization_classified',col),('genetic_summary',gen),('integrated_evidence_matrix',matrix)]:
    df.to_csv(TABLES/f'{name}.csv',index=False)

clinical_summary=pd.DataFrame([
 {'analysis':'stage','n_tests':len(stage),'n_nominal_p_lt_0_05':int((stage.spearman_p<.05).sum()),'n_fdr_lt_0_05':int((stage.fdr_bh_25<.05).sum()),'minimum_fdr':stage.fdr_bh_25.min()},
 {'analysis':'age','n_tests':len(age),'n_nominal_p_lt_0_05':int((age.anova_p<.05).sum()),'n_fdr_lt_0_05':int((age.fdr_bh_25<.05).sum()),'minimum_fdr':age.fdr_bh_25.min()}])
clinical_summary.to_csv(TABLES/'clinical_multiplicity_summary.csv',index=False)

tumour_meta=meta[meta.sample_type=='tumour'].copy()
stage_known_tumour=tumour_meta[tumour_meta.stage.isin(['I','II','III','IV'])].copy()
stage_labelled_normal=meta[(meta.sample_type=='normal') & meta.stage.isin(['I','II','III','IV'])].copy()
cohort_audit=pd.DataFrame([
 {'metric':'all_records','value':len(meta)},
 {'metric':'tumours','value':len(tumour_meta)},
 {'metric':'normals','value':int((meta.sample_type=='normal').sum())},
 {'metric':'stage_known_tumours','value':len(stage_known_tumour)},
 {'metric':'stage_missing_tumours','value':int(tumour_meta.stage.isna().sum())},
 {'metric':'stage_labelled_normals_excluded','value':len(stage_labelled_normal)},
 {'metric':'stage_I_tumours','value':int((stage_known_tumour.stage=='I').sum())},
 {'metric':'stage_II_tumours','value':int((stage_known_tumour.stage=='II').sum())},
 {'metric':'stage_III_tumours','value':int((stage_known_tumour.stage=='III').sum())},
 {'metric':'stage_IV_tumours','value':int((stage_known_tumour.stage=='IV').sum())}])
cohort_audit.to_csv(TABLES/'cohort_audit.csv',index=False)

summary={'n_samples':len(meta),'n_tumour':int((meta.sample_type=='tumour').sum()),
         'n_normal':int((meta.sample_type=='normal').sum()),
         'stage_counts_all_records':meta.stage.value_counts(dropna=False).to_dict(),
         'stage_counts_tumour_only':stage_known_tumour.stage.value_counts().reindex(['I','II','III','IV'],fill_value=0).astype(int).to_dict(),
         'stage_known_tumours':len(stage_known_tumour),'stage_missing_tumours':int(tumour_meta.stage.isna().sum()),
         'stage_labelled_normals_excluded':len(stage_labelled_normal),
         'n_de_rows':len(de),'n_de_fdr_005':int((de.fdr<.05).sum()),
         'stage_nominal':int((stage.spearman_p<.05).sum()),'stage_fdr':int((stage.fdr_bh_25<.05).sum()),
         'age_nominal':int((age.anova_p<.05).sum()),'age_fdr':int((age.fdr_bh_25<.05).sum()),
         'gdsc_tests':len(gdsc),'gdsc_fdr':int(gdsc.passes_fdr_0_05.sum()),'gdsc_robust':int(gdsc.robust_signal.sum()),
         'coloc_records':len(col),'cervical_cin_high_h4':int(((col.phenotype_class=='cervical/CIN')&col.high_h4).sum()),
         'hpv_proxy_high_h4':int(((col.phenotype_class=='HPV/wart proxy')&col.high_h4).sum()),
         'gdsc_scope':'restricted archived table; exploratory only'}
(TABLES/'analysis_summary.json').write_text(json.dumps(summary,indent=2,default=str))

sns.set_theme(style='whitegrid',font_scale=.9)

# Figure 1: analytic design
fig,ax=plt.subplots(figsize=(12,4)); ax.axis('off')
labels=['Processed TCGA-CESC\ntranscriptomic screen','Human genetics\neQTL/colocalization','Functional genomics\nCRISPR/RNAi','Pharmacogenomics\nGDSC + LINCS','Cell context\nCELLxGENE','Claim-specific\ninterpretation']
xs=np.linspace(.08,.92,len(labels))
for i,(x,l) in enumerate(zip(xs,labels)):
    ax.text(x,.55,l,ha='center',va='center',fontsize=10,weight='bold',bbox=dict(boxstyle='round,pad=.55',fc='#e9f1f7',ec='#315a70'))
    if i<len(labels)-1: ax.annotate('',(xs[i+1]-.07,.55),(x+.07,.55),arrowprops=dict(arrowstyle='->',lw=1.5,color='#555'))
ax.text(.5,.12,'Independent evidence domains; no composite causal score and no mandatory sequential promotion',ha='center',fontsize=10,color='#8b1e1e')
fig.tight_layout(); fig.savefig(FIGURES/'Figure1_study_design.png',dpi=300,bbox_inches='tight'); plt.close(fig)

# Figure 2: CRISPR cervical profiles
long=crispr.melt(id_vars=['ModelID','StrippedCellLineName','OncotreeSubtype'],value_vars=GENES,var_name='gene',value_name='Chronos')
fig,ax=plt.subplots(figsize=(10,5.5)); sns.boxplot(data=long,x='gene',y='Chronos',color='#b9d5e5',fliersize=0,ax=ax); sns.stripplot(data=long,x='gene',y='Chronos',color='#234',size=3,jitter=.18,ax=ax)
ax.axhline(-.5,ls='--',c='#b45f06',lw=1,label='dependency threshold (-0.5)'); ax.axhline(-1,ls=':',c='#8b1e1e',lw=1,label='strong dependency (-1)')
ax.set(xlabel='',ylabel='Chronos gene-effect score'); ax.tick_params(axis='x',rotation=30); ax.legend(frameon=False,ncol=2); fig.tight_layout(); fig.savefig(FIGURES/'Figure2_cervical_crispr.png',dpi=300); plt.close(fig)

# Figure 3: cervical vs pan-cancer dependency prevalence
d=dep.sort_values('cervical_pct_lt_m0_5',ascending=False); x=np.arange(len(d)); w=.38
fig,ax=plt.subplots(figsize=(10,5)); ax.bar(x-w/2,d.cervical_pct_lt_m0_5,w,label='Cervical models (n=18)',color='#2878a8'); ax.bar(x+w/2,d.pancancer_pct_lt_m0_5,w,label='Pan-cancer retained summaries',color='#c9a227')
ax.set_xticks(x,d.gene,rotation=30); ax.set_ylabel('Models with Chronos < -0.5 (%)'); ax.legend(frameon=False); fig.tight_layout(); fig.savefig(FIGURES/'Figure3_dependency_selectivity.png',dpi=300); plt.close(fig)

# Figure 4: directly observed quantities; no subjective evidence score.
hm=matrix.set_index('gene').loc[GENES]
vals=pd.DataFrame({
 'Cervical/CIN high-H4 records':hm.n_cervical_cin_high_h4,
 'HPV/wart-proxy high-H4 records':hm.n_hpv_proxy_high_h4,
 'Cervical models Chronos < -0.5 (%)':hm.cervical_pct_lt_m0_5,
 'Pan-cancer models Chronos < -0.5 (%)':hm.pancancer_pct_lt_m0_5,
 'Restricted GDSC moderate associations':hm.n_robust},index=GENES)
scaled=(vals-vals.min())/(vals.max()-vals.min()).replace(0,1)
fig,ax=plt.subplots(figsize=(10,5.8)); sns.heatmap(scaled,cmap='Blues',vmin=0,vmax=1,linewidths=.7,linecolor='white',cbar=False,annot=vals,fmt='g',ax=ax)
ax.set(xlabel='',ylabel=''); ax.set_xticklabels(ax.get_xticklabels(),rotation=25,ha='right'); ax.set_title('Observed evidence quantities (colour scaled within column; annotations are raw values)'); fig.tight_layout(); fig.savefig(FIGURES/'Figure4_observed_evidence.png',dpi=300); plt.close(fig)

print(json.dumps(summary,indent=2,default=str))