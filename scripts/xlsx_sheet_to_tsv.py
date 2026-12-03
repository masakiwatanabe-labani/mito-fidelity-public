#!/usr/bin/env python3
"""xlsx の 1 シートを TSV に書き出す（標準ライブラリのみ）。使い方: xlsx_sheet_to_tsv.py file.xlsx sheet out.tsv"""
import sys, zipfile, re
import xml.etree.ElementTree as ET
p, sheet, out = sys.argv[1:4]
NS = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
z = zipfile.ZipFile(p); ss = []
for ev, el in ET.iterparse(z.open('xl/sharedStrings.xml')):
    if el.tag == NS + 'si': ss.append(''.join(t.text or '' for t in el.iter(NS + 't'))); el.clear()
wb = ET.parse(z.open('xl/workbook.xml')).getroot()
rels = {r.get('Id'): r.get('Target') for r in ET.parse(z.open('xl/_rels/workbook.xml.rels')).getroot()}
def col(ref):
    n = 0
    for ch in re.match(r'[A-Z]+', ref).group(0): n = n * 26 + ord(ch) - 64
    return n - 1
for s in wb.iter(NS + 'sheet'):
    if s.get('name') != sheet: continue
    path = 'xl/' + rels[s.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id')].lstrip('/').replace('xl/', '')
    with open(out, 'w') as fh:
        for ev, el in ET.iterparse(z.open(path)):
            if el.tag == NS + 'row':
                vals = []
                for c in el.iter(NS + 'c'):
                    i = col(c.get('r')); v = c.find(NS + 'v'); t = c.get('t')
                    x = ss[int(v.text)] if (t == 's' and v is not None) else (''.join(k.text or '' for k in c.iter(NS + 't')) if t == 'inlineStr' else (v.text if v is not None else ''))
                    while len(vals) < i: vals.append('')
                    vals.append(x.replace('\t', ' ').replace('\n', ' '))
                fh.write('\t'.join(vals) + '\n'); el.clear()
