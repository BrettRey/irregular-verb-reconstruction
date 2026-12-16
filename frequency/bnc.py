"""BNC all.al.gz (Kilgarriff) by inflection and verbal POS. Use from root.
paradigms.txt is the cached output of dictionary.py (English Wiktionary via
Kaikki, see historical/sources.tsv). Adjust homographs below. be, do and have
have dedicated CLAWS tags including contractions. Retain modals in denominator.
A double verbal tag is counted once. Mixed verb/nonverb tags receive either
zero or half weight. Homonymous verbs e.g. lie remain pooled as in the modern
headword list. Compare against Kilgarriff's high-frequency list independently.
"""
from pathlib import Path
from collections import Counter,defaultdict
import csv,gzip,hashlib
import numpy as np
from study import D,F,Y,bins,counts,fit,save,posterior
cache=Path.home()/'.cache'/'irregular-verb-reconstruction'
raw=cache/'bnc-all.gz'
assert hashlib.sha256(raw.read_bytes()).hexdigest()=='317c4d6135ee4d58216b4c1a02d48cd8f9d1979734981959142f2f4478987d18'
ref={r[2]:int(r[1]) for l in Path('../../development/diagnostic-validity/data/kilgarriff_bnc_lemma.al').read_text(encoding='latin1').splitlines() if len(r:=l.split())==4 and r[3]=='v'}
exclude={'lie':{'laid'},'sit':{'sate'},'bide':{'bidden'},'spin':{'span'},'fight':{'fit'},
         'break':{'breaked'},'heave':{'heft'},'shake':{'shooketh'}}
aux={'vb':'be','vh':'have','vd':'do'}
# Count modal dare alongside lexical uses for alignment with PLAEME.
# The Kilgarriff verb-only reference separates modals.
index={('dare','vm0'):'dare'}
for line in Path('frequency/paradigms.txt').read_text().splitlines():
    w,z,g,d,n=line.split()
    if w in aux.values():continue
    if w=='strike':n='struck|stricken'
    if w=='sow':n+='|sowed'
    for t,field in zip('bizgdn',[w,w,z,g,d,n]):
        for word in set(field.split('|'))-exclude.get(w,set())-{'_'}:
            assert (word,'vv'+t) not in index
            index[word,'vv'+t]=w
def classify(word,tag):
    return aux.get(tag[:2],index.get((word,tag)))
totals=Counter(); data=defaultdict(Counter); audit=[]
with gzip.open(raw,'rt',encoding='latin1') as f:
    for line in f:
        r=line.split()
        if len(r)!=4:continue
        n,word,tag,docs=r
        tags=tag.split('-')
        vs=[t for t in tags if t.startswith('v')]
        if not vs:continue
        group='pure' if len(vs)==len(tags) else 'mixed'
        totals[group]+=int(n)
        matches={classify(word,t) for t in vs}-{None}
        assert len(matches)<=1
        if matches:
            w=matches.pop()
            data[w][group]+=int(n)
            audit.append([w,word,tag,n,group])
words=D['verb']
assert set(words)==set(data)
save('bnc_forms','verb form tag count group',sorted(audit))
summary=[];rows=[]
for weight in [0,.5]:
    denom=totals['pure']+weight*totals['mixed']
    nums=np.array([data[w]['pure']+weight*data[w]['mixed'] for w in words])
    f=nums/denom
    x,b=bins(f)
    y=counts(Y,b)
    print(weight,denom,'bins',y,'reassigned',sum(b!=bins(F)[1]))
    for w,n,i in zip(words,nums,b):rows.append([weight,w,n,denom,n/denom,6-i,ref.get(w,'')])
    for mid in [1100,1200]:
        axes,p=posterior(f,mid)
        qs=axes[0][np.searchsorted(p.sum((1,2)).cumsum(),[.05,.5,.95])]
        for skip in [1,0]:
            dec,_,line,age,_,_=fit(y[None],x,mid,skip)
            summary.append([weight,mid,6-skip,dec[0,0],line[0,0],-age[0],*qs])
save('bnc_counts','mixed_weight verb count denominator rate bin kilgarriff_lemma_count',rows)
save('bnc_fits','mixed_weight mid bins decay ancestral origin individual05 individual50 individual95',summary)
