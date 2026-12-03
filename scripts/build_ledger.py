#!/usr/bin/env python3
"""meta/parsed/*.samples.tsv（GEO SOFT 由来）と meta/ena/*.tsv から ledger/samples.tsv を作り、
データセットごとの n（主比較）を数えて ledger/dataset_counts.tsv に出す。
値は GEO のフィールドをそのまま写す。原著から補った値は evidence に PMID と箇所を書く。
使い方: python3 -I scripts/build_ledger.py"""
import csv, re, collections, os

COLS = ['gse', 'gsm', 'species', 'tissue', 'muscle_name', 'group', 'disease_or_model', 'causal_gene',
        'patient_or_animal_id', 'sex', 'age', 'treatment', 'platform', 'data_type', 'evidence']
NA = 'NA'

def load(gse):
    out = []
    for r in csv.DictReader(open(f'meta/parsed/{gse}.samples.tsv'), delimiter='\t', quoting=csv.QUOTE_NONE):
        d = {'_title': r['title'], '_gpl': r['gpl'], '_gsm': r['gsm'], '_ch': r['channels'], '_desc': ''}
        for f in r['fields'].split(' ; '):
            k, _, v = f.partition('=')
            if k.startswith('characteristics'):
                for kv in v.split(' | '):
                    a, _, b = kv.partition(': ')
                    d[a.strip()] = b.strip()
            elif k.startswith('source_name'): d['_source'] = v.strip()
            elif k == 'description': d['_desc'] = v.strip()
        out.append(d)
    return out

def first(d, keys):
    for k in keys:
        if d.get(k): return d[k]
    return NA

def sex_of(d):
    v = first(d, ['gender', 'Sex', 'sex'])
    return {'M': 'male', 'F': 'female', 'Male': 'male', 'Female': 'female'}.get(v, v)

rows = []
def add(gse, d, **kw):
    r = dict.fromkeys(COLS, NA)
    r.update(gse=gse, gsm=d.get('_gsm', NA), platform=d.get('_gpl', NA))
    r.update({k: (v if v not in ('', None) else NA) for k, v in kw.items()})
    rows.append(r)

# ---------------------------------------------------------------- ヒト ミトコンドリア病
E = 'GEO Sample_title, Sample_source_name_ch1。性別・年齢・筋の種類は GEO に項目なし。対照 3 例（Normal subject 1-3）。原著 PMID 15728662 は Europe PMC に全文なし（抄録のみ確認）'
for d in load('GSE1462'):
    t = d['_title']
    if t.startswith('Normal'): g, dis, gene = 'control', 'healthy control', NA
    elif 'MELAS' in t: g, dis, gene = 'A3243G-MELAS', 'MELAS (m.3243A>G)', 'MT-TL1 (m.3243A>G)'
    elif 'PEO' in t: g, dis, gene = 'A3243G-PEO', 'PEO (m.3243A>G)', 'MT-TL1 (m.3243A>G)'
    else: g, dis, gene = 'mtDNA common deletion', 'single large-scale mtDNA deletion (4977 bp; Series_summary)', 'mtDNA single deletion (核遺伝子なし)'
    add('GSE1462', d, species='Homo sapiens', tissue=d['_source'], group=g, disease_or_model=dis, causal_gene=gene,
        patient_or_animal_id=t, data_type='array (1色, Affymetrix HG-U133A)', evidence=E)

# Kalko 2014 (PMID 24484525) Table 1: P1-P4 = TK2、P5-P9 = mtDNA 大欠失、P10 = SUCLA2。GEO の description に患者番号。
for d in load('GSE43698'):
    st = d.get('sample type', NA); ref = d['_desc'].replace('patient reference in corresponding publication: ', '')
    gene = NA; ev = 'GEO characteristics (tissue, gender, age, sample type), label_ch1=cy3, channel_count=1。筋の種類は GEO になし（原著 Methods: 左大腿四頭筋または三角筋、サンプルごとの対応は不明）'
    if st == 'normal muscle': g = 'control'
    elif st == 'mtDNA depletion':
        if ref in ('P1', 'P2', 'P3', 'P4'): g, gene = 'TK2 deficiency (mtDNA depletion)', 'TK2'; ev += f'。遺伝子は GEO description の {ref} を PMID 24484525 Table 1 と照合'
        elif ref == 'P10': g, gene = 'SUCLA2 (mtDNA depletion)', 'SUCLA2'; ev += '。P10 は PMID 24484525 Table 1 で SUCLA2 変異（TK2 ではない）'
        else: g = 'mtDNA depletion (gene NA)'
    elif st == 'mtDNA deletion': g, gene = 'mtDNA large deletion', 'mtDNA single deletion (核遺伝子なし)'; ev += f'。GEO description の {ref}（PMID 24484525 Table 1 で mtDNA 大欠失）'
    elif st == 'mitochondrial myopathy': g = 'mitochondrial myopathy (unspecified)'; ev += '。description が "*"（原著の患者表に対応なし）。遺伝子型は取得できず'
    else: g = st + ' (non_primary)'; ev += '。UCMD/CMD/DMD の P 番号は別の論文の番号で、Kalko 2014 の P 番号とは別'
    add('GSE43698', d, species='Homo sapiens', tissue=d.get('tissue', NA), group=g, disease_or_model=st, causal_gene=gene,
        patient_or_animal_id=f"{d['_title']} (pub ref: {ref})", sex=sex_of(d), age=d.get('age', NA),
        data_type='array (1色 Cy3, Agilent 8x60K)', evidence=ev)

for d in load('GSE129811'):
    gt = d.get('genotype', NA); pat = d['individual'].startswith('Patient')
    gene = {'Twinkle mutation': 'TWNK', 'single mtDNA deletion': 'mtDNA single deletion (核遺伝子なし)', 'WT': NA}.get(gt, NA)
    g = ('patient' if pat else 'control') + '_' + d['time'].replace(' months', 'm') + '_' + ('untreated' if d['treatment'] == 'control' else 'niacin')
    add('GSE129811', d, species='Homo sapiens', tissue='skeletal muscle', muscle_name=d['_source'], group=g,
        disease_or_model=d['disease state (study group)'] + (f' ({gt})' if pat else ''), causal_gene=gene,
        patient_or_animal_id=d['individual'], treatment=f"{d['treatment']}; time {d['time']}",
        data_type='RNA-seq (BGISEQ-500)', evidence='GEO characteristics (individual, disease state, genotype, treatment, time), source_name=vastus lateralis muscle。性別・年齢は GEO に項目なし。treatment: control = 0 か月（未投与）。Patient1 は 0 か月のサンプルなし')

for d in load('GSE42986'):
    t = d['_title']; musc = d.get('tissue') == 'Skeletal muscle'
    desc = re.sub(r'^(Skeletal [Mm]uscle( \(Psoas\))?|FCL)_', '', t); pres = NA
    m = re.match(r'(FlashFrozen|Isopentane|Autopsy)_(.*)', desc)
    if m: pres, desc = m.group(1), m.group(2)
    gene = NA
    m = re.search(r'(POLG|MPV17|RRM2B|MEF2C deletion|m\.?[0-9_]+[A-Za-z>0-9 .and]*)', desc)
    if m and 'Mito' in desc or (m and 'MEF2C' in desc): gene = m.group(1).strip() + '（GEO Sample_title の表記のまま）'
    add('GSE42986', d, species='Homo sapiens', tissue=d.get('tissue', NA), muscle_name=('psoas (autopsy)' if 'Psoas' in t else NA),
        group=d.get('informatic analysis group', NA), disease_or_model=desc, causal_gene=gene, patient_or_animal_id=NA,
        sex=sex_of(d), age=d.get('age (years)', NA) + (' y' if d.get('age (years)', '').replace('.', '').isdigit() else ''),
        treatment=(f'preservation: {pres}' if pres != NA else NA), data_type='array (1色, Affymetrix HuEx-1.0-ST, custom CDF)',
        evidence='GEO Sample_title, characteristics (tissue, respiratory chain complex deficiency, gender, age (years), informatic analysis group)。個体 ID の項目なし。同じ記述・性別・年齢で FlashFrozen と Isopentane の 2 サンプルがある個体あり（同一個体の重複の可能性）。筋の種類は GEO になし')

for d in load('GSE18715'):
    pat = 'patient' in d['_source']
    add('GSE18715', d, species='Homo sapiens', tissue=d.get('tissue', NA), group=('POLG patient' if pat else 'control'),
        disease_or_model=('POLG1 patient' if pat else 'control subject'), causal_gene=('POLG' if pat else NA), patient_or_animal_id=d['_title'],
        sex=sex_of(d), age=d.get('age', NA) + f" (age group: {d.get('age group', NA)})", data_type='array (1色, Affymetrix HG-U133 Plus 2.0)',
        evidence='GEO Sample_source_name_ch1, characteristics (gender, age, age group, tissue, disease state)。disease state の POLG1〜POLG6 は患者の通し番号。変異の内容・筋の種類は GEO になし。GEO に PMID の登録なし')

# ---------------------------------------------------------------- ヒト 非ミトコンドリア
for d in load('GSE115650'):
    ctrl = d.get('subject status') == 'Control'
    add('GSE115650', d, species='Homo sapiens', tissue=d.get('tissue', NA), group=('control' if ctrl else 'FSHD'),
        disease_or_model=d.get('subject status', NA), causal_gene=(NA if ctrl else 'DUX4 (FSHD1/2)'), patient_or_animal_id=d.get('sample_id', d['_title']),
        sex=sex_of(d), age=d.get('age', NA), data_type='RNA-seq',
        evidence='GEO characteristics (subject status, age, gender, sample_id, batch)。対照は年齢・性別の項目なし。筋の種類はサンプル単位では GEO になし（overall_design: 対照は quadriceps）。GSE140261 と個体が重複（sample_id が一致）')
for d in load('GSE140261'):
    ctrl = d.get('disease state') == 'Control'
    add('GSE140261', d, species='Homo sapiens', tissue=d.get('tissue', NA), group=('control' if ctrl else 'FSHD') + f"_visit{d.get('visit', NA)}",
        disease_or_model=d.get('disease state', NA), causal_gene=(NA if ctrl else 'DUX4 (FSHD1/2)'), patient_or_animal_id=d.get('patient_id', NA),
        treatment=f"visit {d.get('visit', NA)}", data_type='RNA-seq',
        evidence='GEO characteristics (patient_id, disease state, visit, batch)。性別・年齢はサンプル項目なし。GSE115650 と同じ個体（patient_id 34/35 が一致、対照 8 例はすべて GSE115650 の対照と同じ ID）')
for d in load('GSE175861'):
    dx = d.get('clinical diagnosis', NA); ctrl = dx.startswith('unaffected')
    add('GSE175861', d, species='Homo sapiens', tissue=d.get('tissue', NA), group=('control' if ctrl else dx), disease_or_model=dx,
        causal_gene=(NA if ctrl else 'DMD'), patient_or_animal_id=d['_title'], data_type='RNA-seq',
        evidence='GEO characteristics (clinical diagnosis, dystrophin mutation, tissue)。対照は 1 例のみ。性別・年齢・筋の種類は項目なし。GEO に PMID の登録なし')
for d in load('GSE184951'):
    dm = 'DM1' in d.get('disease state', '')
    add('GSE184951', d, species='Homo sapiens', tissue='skeletal muscle', muscle_name='vastus lateralis', group=('DM1' if dm else 'control') + '_' + ('trained' if 'ergometry' in d.get('treatment', '') else 'untreated'),
        disease_or_model=d.get('disease state', NA), causal_gene=('DMPK' if dm else NA), patient_or_animal_id=d['_title'], treatment=d.get('treatment', NA), data_type='RNA-seq',
        evidence='GEO Sample_source_name_ch1 (vastus lateralis), characteristics (disease state, treatment)。DM1 11 例は運動の前後で 2 サンプル（同一個体）。性別・年齢は項目なし')
for d in load('GSE201255'):
    g = d.get('group', NA); src = d['_source']
    add('GSE201255', d, species='Homo sapiens', tissue=d.get('tissue', NA), muscle_name=(NA if src == 'Skeletal Muscle' else src), group=g,
        disease_or_model={'CDM': 'congenital myotonic dystrophy', 'DM1': 'adult-onset DM1', 'PeCo': 'pediatric control', 'AdCo': 'adult control'}.get(g, g),
        causal_gene=('DMPK' if g in ('CDM', 'DM1') else NA), patient_or_animal_id=d['_title'], sex=sex_of(d), age=d.get('age', NA), data_type='RNA-seq (total RNA)',
        evidence='GEO Sample_source_name_ch1（筋の種類）, characteristics (group, Sex, age)。source が "Skeletal Muscle" の 3 例は筋の種類不明')
for d in load('GSE202745'):
    dis = d.get('disease state') == 'Disease'; m = re.search(r'patient (\S+)', d['_title'])
    add('GSE202745', d, species='Homo sapiens', tissue='skeletal muscle', muscle_name=d.get('tissue', NA).replace(' muscle', ''), group=('LGMD-R12' if dis else 'control'),
        disease_or_model=('LGMD-R12 (Series_title)' if dis else 'Healthy'), causal_gene=('ANO5' if dis else NA), patient_or_animal_id=(m.group(1) if m else NA), data_type='RNA-seq',
        evidence='GEO Sample_title（patient 番号）, characteristics (tissue, disease state)。同一個体から最大 3 筋（半膜様筋・外側広筋・大腿直筋）。overall_design: 男性のみ、患者 16・対照 15。年齢はサンプル項目なし')

# ヒト DMD（第 4 版 A-1 で追加。種間射影の陽性対照）
for d in load('GSE6011'):
    dmd = 'DMD' in d['_source']
    add('GSE6011', d, species='Homo sapiens', tissue='skeletal muscle', muscle_name='quadriceps', group=('DMD' if dmd else 'control'), disease_or_model=d['_source'], causal_gene=('DMD' if dmd else NA),
        patient_or_animal_id=d['_title'], sex=sex_of(d), age=d.get('Age', NA), data_type='array (1色, Affymetrix HG-U133A)',
        evidence='GEO Sample_source_name_ch1（quadriceps）, characteristics (sex, Age)。overall_design: DMD は発症前の小児で、ジストロフィン免疫染色の欠損で診断、ステロイド未使用。対照は神経筋疾患の診断がつかなかった診断用検体。本文の n（DMD 22、対照 14）と GEO の数（23、14）が 1 例食い違う')
for d in load('GSE38417'):
    dmd = 'DMD' in d['_source']
    add('GSE38417', d, species='Homo sapiens', tissue=d.get('tissue', NA), group=('DMD' if dmd else 'control'), disease_or_model=d.get('sample type', NA), causal_gene=('DMD' if dmd else NA),
        patient_or_animal_id=d['_title'], age=d.get('age', NA), data_type='array (1色, Affymetrix HG-U133 Plus 2.0)', evidence='GEO characteristics (sample type, age, tissue)。対照 6 例は年齢が unknown。性別・筋の種類は項目なし。GEO に PMID の登録なし')
for d in load('GSE109178'):
    m = re.search(r'\((?:MIDO-)?([A-Za-z0-9]+)', d['_title']); code = m.group(1) if m else NA
    add('GSE109178', d, species='Homo sapiens', tissue='skeletal muscle', muscle_name=d.get('tissue', NA), group=code, disease_or_model=code, causal_gene=NA,
        patient_or_animal_id=d['_title'], sex={'M': 'male', 'F': 'female', 'Male': 'male'}.get(d.get('Sex', NA), d.get('Sex', NA)), age=d.get('age', NA), data_type='array (1色, Affymetrix HG-U133 Plus 2.0)',
        evidence='GEO Sample_title（群の符号はタイトルから）, characteristics (age, tissue, pathology, Sex, mutation)。overall_design: 対照 6、DMD 17、BMD 11、LGMD2I 7、LGMD2B 8。診断の項目が characteristics になく、群はタイトルの符号による')
# ---------------------------------------------------------------- マウス ミトコンドリア
for d in load('GSE224780'):
    ko = d['genotype'] == 'COX10 KO'; mus = d['tissue'] == 'Muscle'
    add('GSE224780', d, species='Mus musculus', tissue=d['tissue'], muscle_name=('calf (gastrocnemius and soleus)' if mus else NA), group=('Cox10 KO' if ko else 'Ctrl'),
        disease_or_model='muscle-specific Cox10 KO', causal_gene='Cox10', patient_or_animal_id=d['_title'], sex=sex_of(d), age=d.get('age (d)', NA) + ' d', data_type='RNA-seq',
        evidence='GEO characteristics (tissue, strain, genotype, age (d), Sex)。GEO の tissue は "Muscle" のみ。筋の種類は PMID 37222423 Methods「Calf (gastrocnemius and soleus) muscle」による。同一マウスの筋・肝・視床下部かどうかは GEO に個体 ID がなく不明')
for d in load('GSE273193'):
    gt = d['genotype']
    add('GSE273193', d, species='Mus musculus', tissue='skeletal muscle', muscle_name=d['tissue'], group=gt, disease_or_model='Chchd10 G58R knock-in × Dele1',
        causal_gene='Chchd10', patient_or_animal_id=d['_title'], age=d.get('age', NA), data_type='array (1色, Clariom S Mouse)',
        evidence='GEO characteristics (age, tissue, genotype)。性別は項目なし。GSE273310（RNA-seq）と同じ個体かどうかは不明')
EVSEX = {}
for _f in ('EV7_sample_information', 'MOESM10_sample_information', 'MOESM11_heart_sample_information'):
    for _l in open(f'meta/lin2024_suppl/{_f}.txt'):
        _p = _l.strip().split(' | ')
        if len(_p) >= 3 and _p[0] != 'Sample': EVSEX[_p[0]] = (_p[1], {'F': 'female', 'M': 'male'}[_p[2]])
EVG = {'Control': 'Chchd10+/+; Dele1+', 'Dele1neg': 'Chchd10+/+; Dele1-/-', 'MutMTstress': 'Chchd10 G58R/+; Dele1+', 'Dele1neg_MutMTstress': 'Chchd10 G58R/+; Dele1-/-'}
for d in load('GSE273310'):
    evg, sx = EVSEX[d['_title']]; grp = EVG[evg]
    ev = 'GEO characteristics (tissue, genotype), Sample_title。性別は Lin 2024（PMID 39379554）の Dataset EV7（腓腹筋）・EV8（前脛骨筋）・EV9（心臓）の sample_information シートを Sample_title で対応させた。Dele1+ は Dele1+/- または +/+。個体 ID は GEO にも Dataset EV にもなく、同一マウスの複数組織か、GSE273193 と同じ個体かは不明'
    if grp != d['genotype']: ev += f"。【食い違い】GEO の characteristics は「{d['genotype']}」だが、Sample_title と Dataset EV7 は Dele1neg_MutMTstress（G58R/+; Dele1-/-）。group はタイトルと EV に合わせた"
    add('GSE273310', d, species='Mus musculus', tissue=('heart' if d['tissue'] == 'Heart' else 'skeletal muscle'), muscle_name=(NA if d['tissue'] == 'Heart' else d['tissue'].replace(' muscle', '')),
        group=grp, disease_or_model='Chchd10 G58R knock-in × Dele1', causal_gene='Chchd10', patient_or_animal_id=d['_title'], sex=sx, age='P28 (Series_overall_design)', data_type='RNA-seq', evidence=ev)
for d in load('GSE273187'):
    c = 'S59L/+' if d['chchd10 genotype'].startswith('S59L') else '+/+'; k = 'Dele1-/-' if d['dele1 genotype'] == '-/-' else 'Dele1+/-'
    add('GSE273187', d, species='Mus musculus', tissue=d['tissue'], group=f'Chchd10 {c}; {k}', disease_or_model='Chchd10 S59L knock-in × Dele1', causal_gene='Chchd10',
        patient_or_animal_id=d['_title'], age=d.get('age', NA), data_type='array (1色, Clariom S Mouse)',
        evidence='GEO characteristics (age, tissue, chchd10 genotype, dele1 genotype)。心臓（補助）。source_name は 1 サンプルで characteristics・タイトルと食い違う（C10WT Dele1 KO rep2 が "C10WT Dele +"）ので characteristics を採った。性別は項目なし')
for d in load('GSE132234'):
    add('GSE132234', d, species='Mus musculus', tissue='C2C12 cells (培養)', group=f"{d['cell state']}; {d['treatment']}; {d['protein expression']}", disease_or_model='ミトコンドリア阻害剤（培養細胞）',
        patient_or_animal_id=d['_title'], treatment=d['treatment'], data_type='RNA-seq', evidence='GEO characteristics (cell line, cell state, protein expression, treatment)。培養系（補助）')
for d in load('GSE273192'):
    add('GSE273192', d, species='Mus musculus', tissue=d['tissue'], group=d['genotype'], disease_or_model='Ckmm-cre Tfam cKO × Dele1', causal_gene='Tfam',
        patient_or_animal_id=d['_title'], age=d.get('age', NA), data_type='array (1色, Clariom S Mouse)', evidence='GEO characteristics (age, tissue=heart, genotype)。骨格筋ではない（除外）')
for g, tis in (('GSE21961', None), ('GSE18119', 'quadriceps femoris')):
    for d in load(g):
        mut = 'mutant' in d['genome/variation']
        add(g, d, species='Mus musculus', tissue=(d['tissue type'] if tis is None else 'skeletal muscle'), muscle_name=(NA if tis is None else d['tissue type']),
            group=('Deletor' if mut else 'WT'), disease_or_model='Deletor (mutant Twinkle overexpressor)', causal_gene='Twnk', patient_or_animal_id=d['_title'], age=d.get('age', NA),
            data_type='array (1色, Affymetrix Mouse430_2)',
            evidence='GEO characteristics (tissue type, age, genome/variation)。性別は項目なし。' + ('組織は小脳・海馬（骨格筋ではない、除外）' if tis is None else '追加探索で発見。GEO に PMID の登録なし（Series_title は Tyynismaa 2010 の内容に対応）'))
for d in load('GSE199201'):
    add('GSE199201', d, species='Mus musculus', tissue='skeletal muscle', muscle_name=d['_source'], group=d['genotype'], disease_or_model='K320E-Twinkle skeletal muscle-specific (K320E-skm)',
        causal_gene='Twnk', patient_or_animal_id=d['_title'], sex=sex_of(d), age=d.get('age', NA), data_type='RNA-seq',
        evidence='GEO characteristics (strain, gender, tissue, age, genotype)。accession は PMID 35765148 本文「GEO ... GSE199201」で確認')
for d in load('GSE198229'):          # 第 5 版で採用。mtDNA 変異（ホモプラスミー）と ANT1 欠損、ヒラメ筋と心臓
    st = d['strain'].strip(); gene = {'CO1V421A': 'mt-Co1', 'ND6P25L': 'mt-Nd6', 'ND5S204F': 'mt-Nd5', 'ANT1-/-': 'Slc25a4'}.get(st, NA)
    add('GSE198229', d, species='Mus musculus', tissue=('skeletal muscle' if d['tissue'] == 'soleus muscle' else d['tissue']), muscle_name=(d['tissue'] if d['tissue'] == 'soleus muscle' else NA),
        group=st, disease_or_model=('C57BL/6 control' if gene == NA else f'{st}（Wallace 研の系統）'), causal_gene=gene, patient_or_animal_id=d['_title'],
        treatment=d['treatment'] + ('' if d['exercise response'] == 'NA' else f"（{d['exercise response']}）"), data_type='RNA-seq',
        evidence='GEO characteristics (treatment, exercise response, tissue, strain)。性別・週齢の項目なし。個体ごとのヘテロプラスミーの値なし（原著 PMID 35482926 でホモプラスミーと記載）')
for d in load('GSE38449'):
    ko = 'knockout' in d['genotype']
    add('GSE38449', d, species='Mus musculus', tissue=d['tissue'], muscle_name=('hind limb skeletal muscle' if d['tissue'] == 'skeletal muscle' else NA), group=('Tk2 KO' if ko else 'WT'),
        disease_or_model='Tk2 knockout', causal_gene='Tk2', patient_or_animal_id=d['_title'], age=d.get('age', NA), data_type='array (1色, Affymetrix MoGene-1.1-ST)',
        evidence='GEO Sample_source_name_ch1, characteristics (strain, age, tissue, genotype)。追加探索で発見。後肢の筋（筋の種類の特定なし）。性別は項目なし。筋と心臓が同一個体かは不明')
for d in load('GSE21189'):
    mut = 'D257A' in d['strain']
    add('GSE21189', d, species='Mus musculus', tissue='skeletal muscle', muscle_name='gastrocnemius', group=('Polg D257A/D257A' if mut else 'Polg +/+'), disease_or_model='mtDNA mutator (Polg D257A, 全身)',
        causal_gene='Polg', patient_or_animal_id=d['_title'], sex=sex_of(d), age=d.get('age', NA), data_type='array (1色, Affymetrix Mouse430_2)',
        evidence='GEO characteristics (strain, gender, age, tissue)。追加探索で発見。全身のノックインで筋特異的ではない')
for g, mn in (('GSE77821', 'M1 (red, slow; overall_design)'), ('GSE77822', 'M2 (white, fast; overall_design)')):
    for d in load(g):
        mut = 'Mutant' in d['genotype/variation']
        add(g, d, species='Mus musculus', tissue='skeletal muscle', muscle_name=mn, group=('Pus1 -/-' if mut else 'WT'), disease_or_model='Pus1 knockout', causal_gene='Pus1',
            patient_or_animal_id=d['_source'].split(', ')[-1], sex=sex_of(d), data_type='array (Agilent 8x60K; overall_design は two-color、GEO の channel_count は 1)',
            evidence='GEO characteristics (strain, tissue, genotype/variation, gender)。追加探索で発見。筋の解剖学的な名前は GEO になし（M1/M2 のみ）。GSE77823 の SubSeries。M1 と M2 は Individual 番号が同じで同一個体の可能性。年齢は項目なし')
for d in load('GSE198071'):
    ko = 'mfn1' in d['genotype']
    add('GSE198071', d, species='Mus musculus', tissue='skeletal muscle', muscle_name='tibialis anterior', group=('Mfn1/2 dKO' if ko else 'wild-type') + '_' + d['age'].replace(' weeks', 'w'),
        disease_or_model='Myl1-Cre Mfn1/Mfn2 二重欠損（速筋線維）', causal_gene='Mfn1; Mfn2', patient_or_animal_id=d['_title'], age=d['age'], data_type='RNA-seq',
        evidence='GEO characteristics (tissue, genotype, age), Series_overall_design（Myl1-Cre、同腹の対照）。追補の追加検索で発見。性別は項目なし')
# ENA PRJEB73353 (Pradhan 2025)
for r in csv.DictReader(open('meta/ena/PRJEB73353.read_run.tsv'), delimiter='\t'):
    al = r['sample_alias']; gt, num, tis = al.split('_')
    add('PRJEB73353', {'_gsm': f"{r['run_accession']} ({r['sample_accession']})", '_gpl': r['instrument_model']}, species='Mus musculus',
        tissue=('skeletal muscle' if tis == 'QF' else 'extraocular muscle'), muscle_name=('quadriceps femoris (QF)' if tis == 'QF' else 'extraocular muscles (EOM)'),
        group=('Deletor' if gt == 'Del' else 'WT'), disease_or_model='Deletor (Twinkle dup353-365)', causal_gene='Twnk', patient_or_animal_id=f'{gt}_{num}',
        sex='male (原著)', age='22-24 months (原著)', data_type='RNA-seq (bulk)',
        evidence='ENA filereport の sample_alias（遺伝子型_番号_組織）。accession は DOI 10.1002/ctm2.70404 の Data Availability「ENA PRJEB73353」。性別・月齢は同論文 Methods（22–24 か月齢のオス）。QF と EOM で番号が同じ個体は同一マウスの可能性（alias のみからは断定できない）')

# ---------------------------------------------------------------- マウス 非ミトコンドリア
for d in load('GSE156267'):
    gt = d['genotype/variation']
    add('GSE156267', d, species='Mus musculus', tissue='skeletal muscle', muscle_name=d['_source'].split('_')[-1], group=gt, disease_or_model='mdx × miR-133b KO', causal_gene=('Dmd' if 'mdx' in gt else NA),
        patient_or_animal_id=d['_title'], age=d.get('age', NA), data_type='RNA-seq', evidence='GEO Sample_source_name_ch1（tibialis anterior）, characteristics (genotype/variation, age, tissue)。性別は項目なし。GEO に PMID の登録なし')
for d in load('GSE127929'):
    add('GSE127929', d, species='Mus musculus', tissue='skeletal muscle', muscle_name=d['_source'].replace(' muscle', ''), group=d['strain'], disease_or_model='mdx/mTR (dystrophin と telomerase RNA の二重欠損)',
        causal_gene=('Dmd; Terc' if 'mdx' in d['strain'] else NA), patient_or_animal_id=d['_title'], sex=sex_of(d), age=d.get('age', NA), data_type='RNA-seq',
        evidence='GEO characteristics (strain, age, Sex), source_name。単純な mdx ではなく mdx/mTR')
for d in load('GSE217928'):
    whole = d['tissue'] == 'Whole muscle'
    add('GSE217928', d, species='Mus musculus', tissue=('skeletal muscle (whole)' if whole else 'isolated muscle fibers'), muscle_name=('tibialis anterior (Sample_title "TA")' if whole else NA),
        group=d['treatment'] + ('_whole' if whole else '_fiber'), disease_or_model='denervation', patient_or_animal_id=d['_title'], treatment=d['treatment'], data_type='RNA-seq',
        evidence='GEO Sample_title, characteristics (tissue, genotype=C57BL/6, treatment)。性別・年齢・除神経後の日数は項目なし')
for d in load('GSE201133'):
    add('GSE201133', d, species='Mus musculus', tissue='skeletal muscle', muscle_name='gastrocnemius', group='denervation_' + d['time'], disease_or_model='denervation (sciatic nerve transection)',
        patient_or_animal_id=d['_title'], treatment=f"{d['treatment']}; {d['time']}", data_type='RNA-seq',
        evidence='GEO characteristics (strain, tissue, treatment, time)。Day0 が対照に当たる（全サンプルの treatment が sciatic nerve transection と登録）。性別・年齢は項目なし')
for d in load('GSE330085'):
    t = d['_title']; tumour = 'C26' in d['treatment']
    add('GSE330085', d, species='Mus musculus', tissue='skeletal muscle', muscle_name=d['tissue'], group=('C26 pre-cachexia' if tumour else 'sham'), disease_or_model='cancer cachexia (C26, pre-cachectic stage)',
        patient_or_animal_id=t, sex=('female' if 'Female' in t else 'male' if 'Male' in t else NA), treatment=d['treatment'], data_type='RNA-seq',
        evidence='GEO Sample_title（性別）, characteristics (tissue, genotype=BALB/c, treatment)。悪液質の発症前の段階（overall_design）。年齢は項目なし')
for d in load('GSE226898'):
    t = d['_title']; kic = '(KIC)' in d['genotype']
    add('GSE226898', d, species='Mus musculus', tissue='skeletal muscle', muscle_name='gastrocnemius', group=('KIC (pancreatic cancer)' if kic else 'KI control'), disease_or_model='pancreatic cancer cachexia (KIC)',
        patient_or_animal_id=t, sex=('male' if 'Male' in t else NA), age=('9-11 weeks' if '9-11 weeks' in t else NA), data_type='RNA-seq',
        evidence='GEO Sample_title（性別・週齢）, characteristics (tissue, genotype)')

os.makedirs('ledger', exist_ok=True)
with open('ledger/samples.tsv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, COLS, delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)

# 集計（確認用）
c = collections.Counter((r['gse'], r['tissue'], r['muscle_name'], r['group']) for r in rows)
with open('ledger/dataset_counts.tsv', 'w') as fh:
    fh.write('gse\ttissue\tmuscle_name\tgroup\tn_samples\n')
    for k, n in sorted(c.items()): fh.write('\t'.join(k) + f'\t{n}\n')
print('samples:', len(rows), 'datasets:', len({r['gse'] for r in rows}))
