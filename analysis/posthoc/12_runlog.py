#!/usr/bin/env python3
"""POST HOC item 12: lines of RUNLOG.tsv for the steps run in R or without a log of their own (12a, 12c, 12e). Reads the result files;
the times are those noted when the steps were run on 2026-12-21. Usage: env/venv/bin/python analysis/posthoc/12_runlog.py"""
import json, time, pandas as pd
OUT = 'analysis/posthoc'
F = pd.read_csv(f'{OUT}/12a_files.tsv', sep='\t', dtype=str).fillna(''); I = pd.read_csv(f'{OUT}/12a_cel_inventory.tsv', sep='\t', dtype=str); P = pd.read_csv(f'{OUT}/12a_pairs.tsv', sep='\t'); M = pd.read_csv(f'{OUT}/12a_matches.tsv', sep='\t', dtype=str)
chk = pd.read_csv(f'{OUT}/12c_procedure_check.tsv', sep='\t'); E = pd.read_csv(f'{OUT}/12e_two_series.tsv', sep='\t'); s = P[P.kind == 'same name']; c = P[P.kind != 'same name']; in22 = M.among_the_22_pairs.str.lower() == 'true'
def runlog(run, **kw):
    with open(f'{OUT}/RUNLOG.tsv', 'a') as f: f.write(f"12\t{run}\t{json.dumps(dict(kw, date=time.strftime('%Y-%m-%d %H:%M')), ensure_ascii=False)}\n")
if not open(f'{OUT}/RUNLOG.tsv').read().endswith('\n'): open(f'{OUT}/RUNLOG.tsv', 'a').write('\n')
runlog('shared_arrays', plan_pushed='2026-12-21 11:39:06 JST', retrieval='2026-12-21 11:39:58 to 11:40:53 JST (12a_fetch_raw.sh; GEO supplementary RAW archives)', archives=int((F.kind == 'archive').sum()),
       cel_files_by_series=I.groupby('series').size().to_dict(), cel_formats=I.groupby('format').size().to_dict(), comparison_run='2026-12-21 11:42 JST (12a_shared_arrays.R), records 11:44 JST (12a_records.py)',
       pairs_same_name=len(s), pairs_with_no_differing_cell=int(s.same_array.sum()), check_pairs=len(c), check_pairs_with_no_differing_cell=int(c.same_array.sum()), check_pairs_cells_differing_min=int(c.cells_differing.min()),
       comparison2_pairs_with_same_intensities=int(M.comparison.str.startswith('2').sum()), comparison2_outside_the_22_pairs=int((M.comparison.str.startswith('2') & ~in22).sum()),
       comparison3_matches=int(M.comparison.str.startswith('3').sum()), comparison3_outside_the_22_pairs=int((M.comparison.str.startswith('3') & ~in22).sum()), packages={'R': '4.6.1', 'affyio': '1.84.0'})
runlog('effects_rma', procedure_check_values_differing_at_4_decimals={r['item']: int(r['values_differing_at_4_decimals']) for _, r in chk.iterrows()}, procedure_check_passed=bool((chk.values_differing_at_4_decimals == 0).all()), run_at='2026-12-21 11:45:01 JST (12c_effects_rma.R); RMA from 11:45:07 JST',
       arrays=23, probe_sets=54675, genes=15467, analysis_genes_measured=9362, method='affy::justRMA, cdfname hgu133plus2cdf; normalisation over the 23 arrays only',
       packages={'R': '4.6.1', 'Bioconductor': '3.24', 'affy': '1.92.0', 'affyio': '1.84.0', 'hgu133plus2cdf': '2.18.0', 'preprocessCore': '1.76.0', 'limma': '4.0.0', 'hgu133plus2.db': '3.13.0'})
runlog('two_series', probe_sets_compared=54675, genes_common=9354, sample_correlation_pearson_median={r.comparison: round(r.pearson, 4) for r in E[E.part.str.startswith('samples, summary')].itertuples()},
       effect_correlation_pearson={r.comparison: round(r.pearson, 4) for r in E[E.part.str.startswith('effects')].itertuples()})
