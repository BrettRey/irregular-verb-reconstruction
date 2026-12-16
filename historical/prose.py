"""Old English frequency dictionary first. Separate class coding from modern links.
Run python3 historical/prose.py. See historical/sources.tsv and frequency/sources.tsv.
"""
import csv, hashlib, json, re, subprocess, unicodedata
from pathlib import Path
from collections import defaultdict, Counter
import html
import numpy as np

here=Path(__file__).resolve().parent
root=here.parent
cache=Path.home()/'.cache/irregular-verb-reconstruction'

def read(file):
    with (root/file).open() as f:
        return list(csv.DictReader(f))

def save(name, rows):
    with (here/('prose_'+name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def checked(name,digest):
    p=cache/name
    assert hashlib.sha256(p.read_bytes()).hexdigest()==digest
    return p

def norm(s):
    return ''.join(c for c in unicodedata.normalize('NFD',s.lower()) if not unicodedata.combining(c)).replace('ð','þ')

def dictionary():
    pdf=checked('cichosz_2022_old_english_frequency.pdf','ddfcdfe163062381c1b4949b6a5d236de52bab7c858bde1d85ba2c37abcee516')
    raw=subprocess.check_output(['pdftotext','-raw',pdf,'-']).decode()
    s=raw.split('FREQUENCYLIST')[1].split('Thedictionary(2725')[0]
    records=re.split(r'F:(\d+),TF:(\d+)',s)
    assert len(records)==3*2725+1
    rows=[]
    for rank,(block,f,tf) in enumerate(zip(records[::3][:-1],records[1::3],records[2::3]),1):
        m=re.search(r'(?m)^'+str(rank)+r' ([a-zæþð]+) ?verb',block)
        if not m: continue
        heads=[m[1]]+re.findall(r'(?m)^([a-zæþð]+) ?verb',block)
        rows.append(dict(rank=rank,heads='|'.join(heads),key=norm(heads[0]),tokens=int(f),texts=int(tf),
                         pooled=int(len(heads)>1),ge=int(heads[0].startswith('ge'))))
    assert len(rows)==870 and sum(r['heads'].count('|')+1 for r in rows)==889
    return rows

def classes():
    source=checked('ang.jsonl','0a2204a8246f4f8adf44ae11ba06a760aa45b62f8f67df4b2747bf4e8dc0802f')
    lex=defaultdict(list)
    with source.open() as stream:
        for line in stream:
            d=json.loads(line)
            if d['pos']!='verb':continue
            kinds=set()
            for t in d.get('inflection_templates',[]):
                if t['name']!='ang-conj':continue
                arg=t['args'].get('1','')
                for code in re.findall(r'<([^>./]+)',arg):
                    kinds.add(code[0] if re.match('[sw][1-7]',code) else code)
            if not kinds: continue
            en=set()
            for m in d.get('descendants',[]):
                for e in ([m] if m.get('lang_code')=='en' else m.get('descendants',[]) if m.get('lang_code')=='enm' else []):
                    if e.get('lang_code')=='en' and e.get('word'): en.add(e['word'].lower())
            lex[norm(d['word'])].append((kinds,en))
    return lex

def bt_index():
    """Explicit dental past or plural plus -en participle. See singleton_sources.tsv."""
    bt=checked('bt.txt','b23d1ae923112f8b2baadee3116706a91db4648f6f3f2f649f20dc55e9445ec6')
    index=defaultdict(list)
    for i,l in enumerate(bt.read_text(encoding="latin1").splitlines(),1):
        if not l.startswith('<B>'): continue
        line=norm(html.unescape(re.sub(r'&([aeiou])-long;',r'\1',l.split(':--')[0][:600].replace('&aelig-acute;','æ'))))
        m=re.match(r'<b>([a-zæþ-]+an)[,; <.]',line)
        if not m:continue
        head=m[1].replace('-','')
        past=re.search(r'<i>p\.</i>\s*(?:ic, he )?-?([a-zæþ]+)\b',line)
        if not past or past[1] in ('beon','wesan','ic','he'):continue
        p=past[1]
        part=re.search(r'<i>pp\.</i>\s*-?([a-zæþ]+)\b',line)
        pp=part[1] if part else ''
        code=''
        if p.endswith(('de','te')) and not pp.endswith('en'):code='w'
        elif pp.endswith('en') and not p.endswith('e') and '<i>pl.</i>' in line[past.end():part.start()]:code='s'
        if code:index[head].append((i,code,p,pp))
    return index

def annotate(rows,lex):
    hall=hall_index()
    bt=bt_index()
    known=defaultdict(set)
    for r in read('results/oe_sources.csv'):
        known[int(r['rank'])].add(r['verb'])
    cohort={r['verb'] for r in read('verbs.csv')}
    old={norm(r['key']) for r in read('historical/inventory.csv')}
    expanded=set(old)
    for r in read('historical/inventory.csv'):
        if '(ge)' in r['label']: expanded.add('ge'+norm(r['key']))
    prior_strong={norm(r['key']) for r in read('historical/review.csv')}
    for r in rows:
        entries=lex[r['key']]
        kinds=set().union(*(e[0] for e in entries))
        group='unknown'
        if not r['pooled'] and len(kinds)==1:
            k=next(iter(kinds))
            group={'s':'strong','w':'weak','pp':'other','i':'other'}.get(k,'unknown')
        # Retain conflicts between lexical sources.
        markers=bt[r['key']]
        r.update(bt='|'.join(sorted(set(m[1] for m in markers))),
                 bt_evidence='|'.join(':'.join(map(str,m)) for m in markers),
                 prior_strong=int(r['key'] in prior_strong))
        r.update(hall_markers='|'.join(hall[r['key']]))
        r['expanded_prior']=int(any(norm(h) in expanded for h in r['heads'].split('|')))
        r.update(entries=len(entries),codes='|'.join(sorted(kinds)),group=group,prior_key=int(r['key'] in old))
        en=set().union(*(e[1] for e in entries))
        r.update(en_path=int(bool(en)),paper_candidates='|'.join(sorted(en & cohort)),
                 prior_mapping='|'.join(sorted(known[r['rank']])))
    return rows

def hall_index():
    hall=checked('hall.txt','b5163aa33f4eab678cf38600a395b538e851d75b0f15decac77ba1dacdbdd153')
    index=defaultdict(list)
    for i,line in enumerate(hall.read_text().splitlines(),1):
        # Only explicit strong markers at the head, never an inferred weak label.
        m=re.match(r'^([±+]?)([a-zæþðāēīōūȳǣ]+)(?: (?:I\. )?\(?sv\.?)?\^[1-7](?!\d)',line)
        if not m:continue
        prefix,h=m.groups()
        for p in {'±':['','ge'],'+':['ge'],'':['']}[prefix]:
            index[p+norm(h)].append(str(i))
    return index

def screen(rows,rule):
    data=[]
    for r in rows:
        group=r['group']
        if rule=='combined_expanded' and r['expanded_prior']:continue
        if rule=='combined_new' and r['prior_key']:continue
        if rule in ('combined','combined_no_ge','bt_only','combined_unique','combined_expanded','combined_new'):
            if rule=='combined_no_ge' and r['ge']:continue
            if rule=='bt_only':
                group='unknown'
            if r['pooled']:group='unknown'
            elif rule=='bt_only' or not r['codes']:
                group={'s':'strong','w':'weak'}.get(r['bt'],'unknown')
            elif group in ('strong','weak') and r['bt'] and r['bt']!=group[0]:
                group='unknown'
            if group=='weak' and r['hall_markers'] and rule!='bt_only':group='unknown'
            if rule=='combined_unique' and r['entries']>1:group='unknown'
        if rule=='one_entry' and r['entries']!=1:group='unknown'
        if rule=='hall':
            if group=='strong' and not r['hall_markers']:group='unknown'
            if group=='weak' and r['hall_markers']:group='unknown'
        if rule=='no_initial_ge' and r['ge']: continue
        if rule=='outside_prior' and r['prior_key']: continue
        data.append(dict(r,state=group))
    return data

def log_contrast(x,y,z,u):
    # Unresolved rows may be strong, weak or neither. For given sizes the
    # smallest strong minus weak gap puts the smallest values in strong and
    # the largest in weak. Reverse to maximize. Empty middle group is allowed.
    t=np.sort(x[u])
    sizes=np.arange(len(t)+1)
    def gap(values):
        a=(x[y].sum()+np.r_[0.,values.cumsum()])/(y.sum()+sizes)
        b=(x[z].sum()+np.r_[0.,values[::-1].cumsum()])/(z.sum()+sizes)
        return (a[:,None]-b)[sizes[:,None]+sizes<=len(t)]
    return dict(ratio=10**(x[y].mean()-x[z].mean()),ratio_low=10**gap(t).min(),
                ratio_high=10**gap(t[::-1]).max())


def summarize(rows):
    bands=[]
    curves=[]
    tests=[]
    windows=[]
    for rule in ['main','combined','combined_no_ge','combined_unique','combined_expanded','combined_new','bt_only','one_entry','hall','no_initial_ge','outside_prior']:
        data=screen(rows,rule)
        subset=[]
        for j in range(7):
            lo=25*2**j
            t=[r for r in data if lo<=r['tokens'] and (j==6 or r['tokens']<2*lo)]
            c=Counter(r['state'] for r in t)
            strong=[r for r in t if r['state']=='strong']
            exact=sum(bool(r['paper_candidates']) for r in strong)
            mapped=sum(bool(r['prior_mapping']) for r in strong)
            both=sum(bool(r['prior_mapping'] and r['paper_candidates']) for r in strong)
            item=dict(rule=rule,lo=lo,hi='' if j==6 else 2*lo-1,total=len(t),strong=c['strong'],
                      weak=c['weak'],other=c['other'],unknown=c['unknown'],min_share=c['strong']/len(t) if t else '',
                      max_share=(c['strong']+c['unknown'])/len(t) if t else '',strong_path=exact,
                      strong_crosswalk=mapped,strong_both=both,strong_either=exact+mapped-both)
            bands.append(item)
            if j<6:subset.append(item)
        # Descriptive power-law projections. Open-ended top band has no fixed width.
        x=np.arange(6)*np.log10(2)
        weights=(x-x.mean())/sum((x-x.mean())**2)
        def slope(k):
            y=np.array([r[k] for r in subset])
            return weights@np.log10(y) if y.min()>0 else None
        def ratio(num,den):
            return slope(num)-slope(den) if slope(num) is not None else ''
        assert all(r['strong']>0 for r in subset), rule
        lo,hi=[np.log10([r[k] for r in subset]) for k in ('min_share','max_share')]
        # Endpoint assignments by the sign of the regression weights are sharp.
        curves.append(dict(rule=rule,n=sum(r['total'] for r in subset),eligible=slope('total'),
            classified_strong=slope('strong'),strong_share=ratio('strong','total'),
            share_low=weights@np.where(weights>0,lo,hi),share_high=weights@np.where(weights>0,hi,lo),
            link_given_strong=ratio('strong_path','strong'),mapped_given_strong=ratio('strong_crosswalk','strong'),
            either_given_strong=ratio('strong_either','strong'),linked_slope=slope('strong_path'),
            level_common_low=max(r['min_share'] for r in subset),level_common_high=min(r['max_share'] for r in subset)))
        for drop in [-1,0,1,2,3,4,5]:
            chosen=np.arange(6)!=drop
            xx=x[chosen]
            ww=(xx-xx.mean())/sum((xx-xx.mean())**2)
            windows.append(dict(rule=rule,omit_lo='' if drop<0 else 25*2**drop,
                share_low=ww@np.where(ww>0,lo[chosen],hi[chosen]),
                share_high=ww@np.where(ww>0,hi[chosen],lo[chosen])))
        # All entries, including the upper tail. Linear share change per 10x.
        for measure in ('tokens','texts'):
            x=np.log10([r[measure] for r in data])
            w=(x-x.mean())/sum((x-x.mean())**2)
            y=np.array([r['state']=='strong' for r in data])
            u=np.array([r['state']=='unknown' for r in data])
            z=np.array([r['state']=='weak' for r in data])
            tests.append(dict(rule=rule,measure=measure,n=len(data),strong=y.sum(),weak=z.sum(),unknown=u.sum(),
                low=w@y+np.minimum(w[u],0).sum(),high=w@y+np.maximum(w[u],0).sum(),
                **log_contrast(x,y,z,u),strong_vs_weak=np.polyfit(x[y|z],y[y|z].astype(float),1)[0]))
    save('bands',bands)
    save('slopes',curves)
    save('all',tests)
    save('windows',windows)

def bridge():
    from scipy.stats import spearmanr
    data=read('results/period_counts.csv')
    out=[]
    for label in ('all','base'):
        t=[r for r in data if label=='all' or r['type']=='base']
        for old in ('oe_base','oe_with_ge'):
            for new in ('celex','bnc'):
                x,y=[np.log10([float(r[k]) for r in t]) for k in (old,new)]
                d=(x-y)-np.median(x-y)
                out.append(dict(group=label,old=old,modern=new,n=len(t),rho=spearmanr(x,y).statistic,
                    median_factor=10**np.median(abs(d)),factor10=sum(abs(d)>=1)))
    save('bridge',out)

if __name__=='__main__':
    rows=annotate(dictionary(),classes())
    combined=screen(rows,'combined')
    for r,c in zip(rows,combined,strict=True):r['combined']=c['state']
    save('inventory',rows)
    summarize(rows)
    bridge()
