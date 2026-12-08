#!/usr/bin/env python3
"""POST HOC item 6 (prereg/POSTHOC_PLAN.md): re-check of the labels of GSE156267 (mdx) and GSE43698 (sex) with evidence other than
the reads at the mutation site. The handling of the labels is not changed. Records re-fetched into analysis/posthoc/06_refetch/.
Usage: env/venv/bin/python analysis/posthoc/06_label_checks.py   -> 06_*.tsv, figures/out/FigureS10_GSE156267_labels.*"""
import sys, re, gzip, io, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, 'figures'); import common as F; plt = F.plt
OUT = 'analysis/posthoc'; RF = f'{OUT}/06_refetch'
# ================= GSE156267
g = pd.read_csv('analysis/v2/mdx_genotype.tsv', sep='\t'); g['library'] = g.title.str.extract(r'\[(.*)\]')[0]; g['replicate'] = g.library.str[-1].astype(int)
g['registered_class'] = np.where(g.registered.str.startswith('mdx'), 'mdx', 'wt')                 # mdx and mdx/miR-133b-/- vs Control and miR-133b-/-
tpm = pd.read_csv('pipeline/gene_level/GSE156267_gene_tpm.tsv', sep='\t'); sym = tpm.symbol; X = np.log2(tpm[g.run].values + 1)
GENES = ['Dmd', 'Myh3', 'Myh8', 'Spp1', 'Postn', 'Lgals3', 'Cd68']; rows = []
for gene in GENES:
    x = X[(sym == gene).values][0]
    for lab, cls in (('corrected (from reads; 7 mdx vs 8 wild type)', g.genotype_from_reads), ('registered (8 mdx or double mutant vs 8 control or miR-133b knockout)', g.registered_class)):
        a, b = x[(cls == 'mdx').values], x[(cls == 'wt').values]; t = stats.ttest_ind(a, b, equal_var=False)
        rows.append(dict(gene=gene, labels=lab, n_mdx=len(a), n_wt=len(b), mean_log2_tpm_mdx=a.mean(), mean_log2_tpm_wt=b.mean(), difference=a.mean() - b.mean(), welch_t=t.statistic, welch_p=t.pvalue))
E6 = pd.DataFrame(rows); E6.to_csv(f'{OUT}/06_GSE156267_marker_genes.tsv', sep='\t', index=False, float_format='%.4g')
per = g[['run', 'gsm', 'library', 'registered', 'replicate', 'C', 'T', 'genotype_from_reads']].copy()
for gene in GENES: per[f'{gene}_tpm'] = tpm.loc[(sym == gene).values, g.run].values[0]
# pattern of the disagreement: libraries in the order of their numbers (GRL16017 ... GRL16032) against the order of the GEO records
per['position_in_GEO_and_SRA'] = np.arange(1, 17); lib_sorted = sorted(per.library, key=lambda s: int(re.search(r'GRL(\d+)', s).group(1)))
per['library_at_this_position_if_files_were_in_library_number_order'] = lib_sorted; per['genotype_implied_by_that_library'] = ['mdx' if re.search(r'-D', l) else 'wt' for l in lib_sorted]
per['implied_agrees_with_reads'] = [('' if pd.isna(r) else str(r == i)) for r, i in zip(per.genotype_from_reads, per.genotype_implied_by_that_library)]
per.to_csv(f'{OUT}/06_GSE156267_samples.tsv', sep='\t', index=False, float_format='%.3f')
# principal components: log2(TPM + 1), genes with mean TPM >= 1, centred by gene
keep = tpm[g.run].values.mean(1) >= 1; Z = X[keep] - X[keep].mean(1, keepdims=True); U_, S_, Vt = np.linalg.svd(Z, full_matrices=False); pc = (Vt[:2] * S_[:2, None]).T; ve = S_ ** 2 / (S_ ** 2).sum()
per['PC1'] = pc[:, 0]; per['PC2'] = pc[:, 1]; per[['run', 'library', 'registered', 'genotype_from_reads', 'PC1', 'PC2']].to_csv(f'{OUT}/06_GSE156267_pca.tsv', sep='\t', index=False, float_format='%.3f')
fig, axs = plt.subplots(1, 3, figsize=(F.W, 3.1)); fig.subplots_adjust(left=0.07, right=0.99, bottom=0.27, top=0.78, wspace=0.32)
MK = {'Control': 'o', 'miR-133b-/-': 's', 'mdx': '^', 'mdx/miR-133b-/-': 'D'}
for ax, (ttl, cls) in zip(axs[:2], (('Coloured by genotype from reads', g.genotype_from_reads.fillna('no read')), ('Coloured by registered genotype', g.registered_class))):
    for i in range(16):
        c = {'mdx': F.ORANGE, 'wt': F.BLUE, 'no read': F.GREY}[cls.iloc[i]]; ax.scatter(pc[i, 0], pc[i, 1], s=22, color=c, marker=MK[g.registered.iloc[i]], edgecolor='white', linewidth=0.5)
    ax.set_title(ttl, fontsize=7); ax.set_xlabel(f'PC1 ({ve[0]:.0%} of variance)'); ax.set_ylabel(f'PC2 ({ve[1]:.0%})')
from matplotlib.lines import Line2D
axs[0].legend(handles=[Line2D([], [], marker='o', ls='', color=F.ORANGE, ms=4, label='mdx'), Line2D([], [], marker='o', ls='', color=F.BLUE, ms=4, label='wild type'), Line2D([], [], marker='o', ls='', color=F.GREY, ms=4, label='no read at the site')], fontsize=5.5, loc='upper center', bbox_to_anchor=(0.5, -0.24), ncol=3, columnspacing=1.0, handletextpad=0.3)
axs[1].legend(handles=[Line2D([], [], marker=m, ls='', color=F.INK2, ms=3.5, label=k) for k, m in MK.items()], fontsize=5.2, loc='upper center', bbox_to_anchor=(0.5, -0.24), ncol=4, columnspacing=0.8, handletextpad=0.2, title='registered group (marker shape, all panels)', title_fontsize=5.2)
ax = axs[2]; dmd = per.Dmd_tpm.values; my = per.Myh3_tpm.values
for i in range(16):
    c = {'mdx': F.ORANGE, 'wt': F.BLUE}.get(g.genotype_from_reads.iloc[i], F.GREY); ax.scatter(dmd[i], my[i], s=22, color=c, marker=MK[g.registered.iloc[i]], edgecolor='white', linewidth=0.5)
ax.set_yscale('log'); ax.set_xlabel(F.gene('Dmd') + ' (TPM)'); ax.set_ylabel(F.gene('Myh3') + ' (TPM, log scale)'); ax.set_title('Dystrophin and a regeneration marker', fontsize=7)
fig.text(0.012, 0.885, 'GSE156267: principal components and marker genes under the two labellings', fontsize=8, fontweight='bold'); fig.text(0.012, 0.985, 'POST HOC (QUALITY CONTROL)', fontsize=5.5, color='white', va='top', bbox=dict(boxstyle='round,pad=0.25', fc=F.INK2, ec='none'))
F.save(fig, 'FigureS10_GSE156267_labels', main=False)
# records re-fetched
def sect(path): return [l for l in open(path, errors='replace') if not l.startswith('!Platform_') and not l.startswith('^PLATFORM')]
new, old = sect(f'{RF}/GSE156267.soft.txt'), sect('meta/geo_soft/GSE156267.soft.txt'); ri_new = pd.read_csv(f'{RF}/PRJNA657240.runinfo.csv'); ri_old = pd.read_csv('meta/sra/PRJNA657240.runinfo.csv'); cols = ['Run', 'Experiment', 'Sample', 'BioSample', 'SampleName', 'LibraryName', 'spots', 'bases', 'RunHash', 'ReadHash']
ri_new = ri_new[ri_new.Run.str.startswith('SRR', na=False)].sort_values('Run').reset_index(drop=True); ri_old = ri_old[ri_old.Run.str.startswith('SRR', na=False)].sort_values('Run').reset_index(drop=True)
bs = open(f'{RF}/GSE156267.biosample.xml').read(); bsr = []
for m in re.finditer(r'<BioSample .*?accession="(SAMN\d+)".*?</BioSample>', bs, re.S):
    b = m.group(0); bsr.append(dict(biosample=m.group(1), title=re.search(r'<Title>(.*?)</Title>', b).group(1), gsm=(re.search(r'db="GEO"[^>]*>(GSM\d+)<', b) or re.search(r'(GSM\d+)', b)).group(1), attributes='; '.join(f'{a}={v}' for a, v in re.findall(r'<Attribute attribute_name="([^"]*)"[^>]*>(.*?)</Attribute>', b))))
BS = pd.DataFrame(bsr).merge(g[['gsm', 'title', 'run']], on='gsm', how='left').rename(columns={'title_x': 'biosample_title', 'title_y': 'geo_title'}); BS['titles_agree'] = BS.biosample_title == BS.geo_title; BS.to_csv(f'{OUT}/06_GSE156267_biosample.tsv', sep='\t', index=False)
chk = dict(retrieved=open(f'{RF}/retrieved_at.txt').read().strip(), GSE156267_soft_series_and_sample_sections_identical=new == old, GSE156267_soft_lines_compared=len(new),
           GSE156267_runinfo_identical_in_key_columns=bool(ri_new[cols].fillna('').astype(str).equals(ri_old[cols].fillna('').astype(str))), GSE156267_runs=len(ri_new), GSE156267_run_to_GSM_as_in_manifest=bool((ri_new.set_index('Run').SampleName.reindex(g.run).values == g.gsm.values).all()),
           GSE156267_biosamples=len(BS), GSE156267_biosample_titles_agree_with_GEO=bool(BS.titles_agree.all()), GSE43698_soft_identical=open(f'{RF}/GSE43698.soft.txt', 'rb').read() == open('meta/geo_soft/GSE43698.soft.txt', 'rb').read())
# ================= GSE43698: probes of the sex call
l = open('meta/platforms/GPL13607.full.txt', errors='replace').read().split('\n'); b = l.index('!platform_table_begin'); e = l.index('!platform_table_end'); A = pd.read_csv(io.StringIO('\n'.join(l[b + 1:e])), sep='\t', quoting=3, dtype=str); A = A[(A.ControlType == '0') & (A.GeneName.fillna('') != '')]
sm = gzip.open('analysis/p4/heldout/GSE43698_series_matrix.txt.gz', 'rt', errors='replace').read().split('\n'); b = sm.index('!series_matrix_table_begin'); e = sm.index('!series_matrix_table_end'); Mx = pd.read_csv(io.StringIO('\n'.join(sm[b + 1:e])), sep='\t', index_col=0); Mx.index = Mx.index.astype(str); Mx.columns = [c.strip('"') for c in Mx.columns]
if np.nanmax(Mx.values) > 100: Mx = np.log2(Mx)
SEXG = ['XIST', 'RPS4Y1', 'DDX3Y', 'KDM5D', 'UTY', 'EIF1AY']; sc = pd.read_csv('analysis/p4/real/qc/GSE43698_sex_call.tsv', sep='\t'); five = sc[sc.sex_registered != sc.sex_expr].gsm.tolist(); SG = pd.read_csv('analysis/p4/real/qc/sex_genes.tsv', sep='\t'); SG = SG[SG.dataset == 'GSE43698']; pr = []
for gene in SEXG:
    a = A[A.GeneName == gene]; ids = [i for i in a.ID if i in Mx.index]; mean = Mx.loc[ids].mean(1); used = mean.idxmax(); stored = SG[SG.gene == gene].set_index('sample').value.reindex(Mx.columns)
    for i in ids:
        r = dict(gene=gene, probe_id=i, probe_name=a.set_index('ID').ProbeName[i], mean_log2_all_29=mean[i], used_for_the_call=i == used, agrees_with_stored_values=bool(np.allclose(Mx.loc[i].values, stored.values, atol=6e-3)) if i == used else '')
        r.update({s: Mx.loc[i, s] for s in five}); r['median_registered_male_concordant'] = Mx.loc[i, sc[(sc.sex_registered == 'male') & (sc.sex_expr == 'male')].gsm].median(); r['median_registered_female_concordant'] = Mx.loc[i, sc[(sc.sex_registered == 'female') & (sc.sex_expr == 'female')].gsm].median(); pr.append(r)
PR = pd.DataFrame(pr); PR.to_csv(f'{OUT}/06_GSE43698_sex_probes.tsv', sep='\t', index=False, float_format='%.3f')
# GEO record of the five samples (title, description = patient reference in the paper)
soft = open(f'{RF}/GSE43698.soft.txt', errors='replace').read().split('^SAMPLE = ')[1:]; gr = []
for s in soft:
    gsm = s.split('\n')[0].strip(); f = lambda k: '; '.join(re.findall(rf'!{k} = (.*)', s))
    gr.append(dict(gsm=gsm, title=f('Sample_title'), characteristics=f('Sample_characteristics_ch1'), description=f('Sample_description'), last_update=f('Sample_last_update_date')))
GR = pd.DataFrame(gr).merge(sc[['gsm', 'sex_registered', 'sex_expr', 'sex_score']], on='gsm'); GR.to_csv(f'{OUT}/06_GSE43698_geo_records.tsv', sep='\t', index=False)
import json; json.dump(chk, open(f'{OUT}/06_refetch_check.json', 'w'), indent=1)
pd.set_option('display.width', 250, 'display.max_columns', 40, 'display.max_colwidth', 70); print(json.dumps(chk, indent=1)); print(E6.round(3).to_string(index=False)); print(per[['library', 'registered', 'genotype_from_reads', 'library_at_this_position_if_files_were_in_library_number_order', 'genotype_implied_by_that_library', 'implied_agrees_with_reads', 'Dmd_tpm', 'Myh3_tpm']].to_string(index=False))
print(f'PCA genes {int(keep.sum())}, variance PC1 {ve[0]:.3f} PC2 {ve[1]:.3f}'); print(PR[PR.used_for_the_call].drop(columns=['probe_name']).round(2).to_string(index=False)); print(PR.groupby('gene').size().to_string()); print(GR[GR.gsm.isin(five)].to_string(index=False)); print(BS[['biosample', 'gsm', 'biosample_title', 'titles_agree', 'attributes']].head(4).to_string(index=False))
