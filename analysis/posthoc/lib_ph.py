"""Shared loader for the post hoc analyses (prereg/POSTHOC_PLAN.md). Imports the Phase 4 code unchanged (no call of main())."""
import sys, os, json, time, importlib, numpy as np, pandas as pd
sys.argv = ['posthoc', 'real']; sys.path.insert(0, 'analysis/p4')
P4 = importlib.import_module('02_phase4'); L, P, C, TC, T = P4.L, P4.P, P4.C, P4.TC, P4.T
OUT = 'analysis/posthoc'; K = list(P4.GROUPS); NB = L.NB
MODS = pd.read_csv('analysis/genes/modules.tsv', sep='\t'); MODS['ens'] = MODS.gene_id.str.split('.').str[0]
def gset(prefix): return set(MODS[MODS.gene_set.str.startswith(prefix)].ens)
def ctilde(c, n, v):                       # per resample column; same formula as analysis/exploratory/explore.py
    g = (c * n).sum(0) / ((n ** 2).sum(0) - v.sum(0)); return c - g * n
def pct(a, p): return float(np.nanpercentile(a, p))
def runlog(item, run, **kw):
    new = not os.path.exists(f'{OUT}/RUNLOG.tsv')
    with open(f'{OUT}/RUNLOG.tsv', 'a') as f:
        if new: f.write('item\trun\tdetails\n')
        f.write(f"{item}\t{run}\t{json.dumps(dict(kw, date=time.strftime('%Y-%m-%d %H:%M')), ensure_ascii=False)}\n")
TARGETS = [('GSE43698_mito', 'GSE43698 (TK2, mtDNA deletion)', 'human mitochondrial'), ('GSE129811_0m', 'GSE129811 (TWNK, mtDNA deletion)', 'human mitochondrial'), ('GSE18715', 'GSE18715 (POLG)', 'human mitochondrial'),
           ('GSE1462', 'GSE1462 (extra)', 'human mitochondrial, extra'), ('GSE42986_muscle', 'GSE42986 (extra)', 'human mitochondrial, extra'), ('GSE43698_dystrophy', 'GSE43698 dystrophies', 'human dystrophy'),
           ('GSE6011_DMD', 'GSE6011 (DMD)', 'human dystrophy'), ('GSE38417_DMD', 'GSE38417 (DMD)', 'human dystrophy'), ('GSE109178_DMD', 'GSE109178 (DMD)', 'human dystrophy'),
           ('GSE132234_3inhibitors', 'Myotubes, 3 inhibitors', 'control'), ('GSE221210_steady', 'Exercise training', 'control')]
MOUSE_EN = {'GSE273310': 'Chchd10 G58R (GSE273310)', 'GSE224780': 'Cox10 knockout (GSE224780)', 'GSE199201': 'Twinkle K320E (GSE199201)', 'GSE18119': 'Twinkle Deletor (GSE18119)', 'CRA022003': 'Polg, muscle-specific (CRA022003)',
            'GSE21189': 'Polg D257A mutator (GSE21189)', P4.MDX: 'mdx (GSE156267, regrouped)', 'GSE217928': 'Denervation (GSE217928)', 'GSE330085': 'C26 cachexia (GSE330085)'}
