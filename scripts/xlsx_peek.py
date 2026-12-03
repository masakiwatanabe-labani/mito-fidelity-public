#!/usr/bin/env python3
"""xlsx を標準ライブラリだけで覗く: シート名、行数、先頭の数行。使い方: xlsx_peek.py file.xlsx [nrows] [maxcols]"""
import sys, zipfile, re
import xml.etree.ElementTree as ET
p = sys.argv[1]; nrows = int(sys.argv[2]) if len(sys.argv) > 2 else 3; maxc = int(sys.argv[3]) if len(sys.argv) > 3 else 12
NS = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
z = zipfile.ZipFile(p)
ss = []
if 'xl/sharedStrings.xml' in z.namelist():
    for ev, el in ET.iterparse(z.open('xl/sharedStrings.xml')):
        if el.tag == NS + 'si': ss.append(''.join(t.text or '' for t in el.iter(NS + 't'))); el.clear()
wb = ET.parse(z.open('xl/workbook.xml')).getroot()
rels = {r.get('Id'): r.get('Target') for r in ET.parse(z.open('xl/_rels/workbook.xml.rels')).getroot()}
only = sys.argv[4] if len(sys.argv) > 4 else None
for s in wb.iter(NS + 'sheet'):
    if only and s.get('name') != only: continue
    rid = s.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id'); path = 'xl/' + rels[rid].lstrip('/').replace('xl/', '')
    n = 0; shown = []; ncol = 0
    for ev, el in ET.iterparse(z.open(path)):
        if el.tag == NS + 'row':
            n += 1
            if n <= nrows:
                vals = []
                for c in el.iter(NS + 'c'):
                    v = c.find(NS + 'v'); t = c.get('t')
                    if t == 's' and v is not None: vals.append(ss[int(v.text)])
                    elif t == 'inlineStr': vals.append(''.join(x.text or '' for x in c.iter(NS + 't')))
                    else: vals.append(v.text if v is not None else '')
                ncol = max(ncol, len(vals)); shown.append(vals)
            el.clear()
    print(f'## sheet "{s.get("name")}" rows={n} cols(first rows)={ncol}')
    for v in shown: print('   ', ' | '.join(str(x)[:(400 if only else 28)] for x in v[:maxc]) + (f' … (+{len(v)-maxc})' if len(v) > maxc else ''))
