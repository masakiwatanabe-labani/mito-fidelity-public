#!/usr/bin/env python3
"""POST HOC item 8-1 and 8-2 (prereg/POSTHOC_PLAN.md version 1.1): assigned miR-133b genotype of the 16 files of GSE156267 and reads in the
deleted region of the knockout allele.
Deleted region: the floxed stem-loop sequence printed in Heyer et al. 2012 (J Neurosci 32:10887; Methods), 251 bases, which has one exact
match in GRCm39, chr1:20752935-20753185 (+ strand). Cre recombination removes it (MGI:5433550).
Reads (08b_mir133b_reads.sh) are placed without gaps on the region +/- 60 bases (overlap >= 30 bases, <= 3 mismatches), as in
pipeline/09b_mdx_count.py. Counted: reads overlapping the deleted region by >= 20 bases.
Rule (fixed in the plan; raw numbers of reads): reference = the 8 files assigned wild-type miR-133b. If their minimum is below 3, the whole check
is 'cannot be confirmed by this method'. Otherwise a file with fewer reads than 1/10 of that minimum is 'consistent with knockout';
otherwise, with 3 or more reads, 'consistent with wild type'; otherwise 'undetermined'.
Usage: env/venv/bin/python analysis/posthoc/08c_mir133b_count.py   -> analysis/posthoc/08_miR133b_genotype.tsv, 08_miR133b_crosstab.tsv"""
import pandas as pd, numpy as np, json, sys
sys.path.insert(0, 'analysis/posthoc')
D = 'analysis/posthoc/08_reads'; ref = open(f'{D}/mir133b_floxed_pm60.fa').read().split('\n')[1]; S, E = 60, 60 + 251; rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
a = pd.read_csv('analysis/posthoc/06_GSE156267_samples.tsv', sep='\t'); ri = pd.read_csv('analysis/posthoc/06_refetch/PRJNA657240.runinfo.csv').set_index('Run'); tpm = pd.read_csv('pipeline/gene_level/GSE156267_gene_tpm.tsv', sep='\t')
desc = {}; g = None
for l in open('analysis/posthoc/06_refetch/GSE156267.soft.txt', errors='replace'):
    if l.startswith('^SAMPLE'): g = l.split('=')[1].strip()
    elif l.startswith('!Sample_description') and g: desc[g] = l.split('=', 1)[1].strip()
host = tpm[tpm.symbol.isin(['Lincmd1', 'Mir206', 'Mir133b'])].set_index('symbol'); rows = []
for r in a.itertuples():
    n_placed = n_del = n_flank = 0; plus = 0
    for l in open(f'{D}/{r.run}.hits.txt'):
        s = l.strip()
        if not s or set(s) - set('ACGTN'): continue
        for strand, q in (('+', s), ('-', rc(s))):
            hit = None
            for i in range(0, len(q) - 20, 7):
                j = ref.find(q[i:i + 20])
                if j >= 0: hit = j - i; break
            if hit is None: continue
            lo, hi = max(hit, 0), min(hit + len(q), len(ref)); ov = hi - lo; mm = sum(1 for k in range(len(q)) if 0 <= hit + k < len(ref) and q[k] != ref[hit + k])
            if ov >= 30 and mm <= 3:
                n_placed += 1; d = min(hi, E) - max(lo, S)
                if d >= 20: n_del += 1; plus += strand == '+'
                else: n_flank += 1
            break
    lib = r.library_at_this_position_if_files_were_in_library_number_order; sym = lib.split('-')[1].rstrip('0123456789')
    rows.append(dict(run=r.run, gsm=r.gsm, registered_title=f'{r.registered} [{r.library}]', geo_description=desc.get(r.gsm, ''), position_in_GEO_and_SRA=r.position_in_GEO_and_SRA, library_assumed=lib, symbol=sym,
                     Dmd_assumed={'C': 'wt', 'M': 'wt', 'D': 'mdx', 'DM': 'mdx'}[sym], Dmd_from_reads=r.genotype_from_reads if isinstance(r.genotype_from_reads, str) else 'no reads at the site', in_main_analysis=isinstance(r.genotype_from_reads, str),
                     miR133b_assigned={'C': 'wt', 'D': 'wt', 'M': 'ko', 'DM': 'ko'}[sym], spots=int(ri.spots[r.run]), reads_placed_region_pm60=n_placed, reads_deleted_region=n_del, reads_flank_only=n_flank, reads_deleted_region_same_strand_as_reference=plus,
                     reads_deleted_region_per_million=n_del / ri.spots[r.run] * 1e6, Lincmd1_tpm=float(host.loc['Lincmd1', r.run]), Mir206_tpm=float(host.loc['Mir206', r.run]), Mir133b_tpm=float(host.loc['Mir133b', r.run])))
T = pd.DataFrame(rows); assert all(d.startswith(l) for d, l in zip(T.geo_description, T.library_assumed)), 'GEO description does not follow the library-number order'
m = int(T[T.miR133b_assigned == 'wt'].reads_deleted_region.min())
if m < 3: T['call'] = 'cannot be confirmed by this method'; T['agrees_with_assignment'] = ''
else:
    T['call'] = ['consistent with knockout' if n < m / 10 else 'consistent with wild type' if n >= 3 else 'undetermined' for n in T.reads_deleted_region]
    T['agrees_with_assignment'] = [('undetermined' if c == 'undetermined' else str((c == 'consistent with knockout') == (g == 'ko'))) for c, g in zip(T.call, T.miR133b_assigned)]
T.to_csv('analysis/posthoc/08_miR133b_genotype.tsv', sep='\t', index=False, float_format='%.4f')
X = pd.crosstab(T.Dmd_from_reads, T.miR133b_assigned); X.to_csv('analysis/posthoc/08_miR133b_crosstab.tsv', sep='\t')
pd.set_option('display.width', 300); pd.set_option('display.max_columns', 40)
print(T[['run', 'library_assumed', 'Dmd_from_reads', 'miR133b_assigned', 'spots', 'reads_placed_region_pm60', 'reads_deleted_region', 'reads_flank_only', 'reads_deleted_region_same_strand_as_reference', 'reads_deleted_region_per_million', 'Lincmd1_tpm', 'call', 'agrees_with_assignment']].round(3).to_string(index=False))
print(X); print('minimum of the 8 files assigned wild type:', m); print(T.agrees_with_assignment.value_counts().to_dict())
from lib_ph import runlog
runlog('8', 'miR133b_reads', region='chr1:20752935-20753185 (GRCm39)', min_reads_assigned_wt=m, calls=T.call.value_counts().to_dict(), agreement=T.agrees_with_assignment.value_counts().to_dict())
