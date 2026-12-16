"""Audit S1 inclusion against historical class evidence. Run from project root."""
from collections import defaultdict
import csv,json,re,subprocess
from pathlib import Path
from prose import here,root,cache,read,norm,classes,checked
def write(name,rows):
    with (here/('cohort_'+name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def source():
    hashes={n:h for h,n in (l.split() for l in (root/'sources.sha256').read_text().splitlines())}
    def load(ext):
        name='lieberman_2007_irregular_verbs_'+ext
        p=checked(Path.home()/'pdf-inbox'/name,hashes[name])
        return subprocess.check_output(['pdftotext','-layout',p,'-']).decode()
    ms=load('manuscript.pdf')
    si=load('supplement.pdf')
    rows={}
    for line in ms.splitlines():
        f=line.split('•')
        if len(f)<7 or not f[1].isdigit():continue
        w,n,new,mid,old,ref,mref=f[:7]
        assert w not in rows
        rows[w]=dict(verb=w,count=int(n),old=int(old),middle=int(mid),modern=int(new),oe_ref=ref,me_ref=mref)
    assert len(rows)==249 and sum(r['old'] for r in rows.values())==177
    table={w:(oe,me,mo) for w,oe,me,mo in re.findall(r'(?m)^\s*([a-z]+)\s+(\d+)\s+(\d+)\s+(\d+)\s+[\d.]+ · 10−\d',si)}
    assert rows.keys()==table.keys()
    for w,r in rows.items():
        expected=(str(r['old'])+r['oe_ref'].replace('N',''),str(r['middle'])+r['me_ref'].replace('N',''),str(r['modern']))
        assert table[w]==expected,(w,table[w],expected)
    return rows

def build():
    rows=source()
    lex=classes()
    links=defaultdict(set)
    for k,entries in lex.items():
        for _,paths in entries:
            for w in paths & rows.keys():links[w,k].add('forward')
    file=checked('en-verbs.jsonl',(here/'english.sha256').read_text().split()[0])
    for l in file.open():
        d=json.loads(l)
        w=d['word']
        if w not in rows or not any(t['name']=='en-verb' for t in d.get('head_templates',[])):continue
        for t in d.get('etymology_templates',[]):
            a=t.get('args',{})
            if t['name'] in ('inh','inherited') and a.get('2')=='ang' and a.get('3'):
                links[w,norm(a['3'])].add('reverse')
    byrank={r['key']:r for r in read('historical/prose_inventory.csv')}
    for r in read('results/oe_sources.csv'):
        if r['optional_ge']=='0':links[r['verb'],norm(r['headword'])].add('prior')
    records=[]
    for (w,k),e in sorted(links.items()):
        codes=set().union(*(v[0] for v in lex[k]))
        r=byrank.get(k,{})
        records.append(dict(verb=w,key=k,paths='|'.join(sorted(e)),codes='|'.join(sorted(codes)),rank=r.get('rank',''),prose_class=r.get('combined','')))
    # The family map predates this screen. Expand only by recombining its
    # recorded affixes and stems. This detects spellings, not derivations.
    from prose import hall_index
    hall=hall_index()
    parts=[l.split() for l in (here/'family_map.txt').read_text().splitlines() if l and not l.startswith('#')]
    prefixes={norm(p) for line in parts for p in line[1:]}
    stems={norm(line[0]) for line in parts}
    wider=stems|{k for k,entries in lex.items() if any('s' in t[0] for t in entries)}
    for t in records:
        k=t['key']
        t['hall']='|'.join(hall[k])
        t['splits']='|'.join(sorted(p+'+'+k[len(p):] for p in prefixes if k.startswith(p) and k[len(p):] in stems))
        t['wide_splits']='|'.join(sorted(p+'+'+k[len(p):] for p in prefixes if k.startswith(p) and k[len(p):] in wider))
    for w,r in rows.items():
        match=[t for t in records if t['verb']==w and t['codes']]
        codes=set(c for t in match for c in t['codes'].split('|'))
        strong=[t for t in match if t['codes']=='s']
        r.update(class_set='|'.join(sorted(codes)),strong_keys='|'.join(t['key'] for t in strong),
                 wide_split=int(any(t['wide_splits'] for t in strong)),
                 strong_split=int(any(t['splits'] for t in strong)),
                 strong_hall=int(any(t['hall'] for t in strong)),
                 strong_both=int(any('forward' in t['paths'] and 'reverse' in t['paths'] for t in strong)),
                 strong_prose=int(any(t['prose_class']=='strong' for t in strong)))
    write('links',records)
    write('labels',list(rows.values()))
if __name__=='__main__':build()
