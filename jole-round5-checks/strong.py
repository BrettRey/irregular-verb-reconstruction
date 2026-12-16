"""Refit existing broad label subset. No revised subclass assignments."""
import sys
from pathlib import Path
from collections import Counter
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'jole-round5-checks'))
import selection as s
lab=s.np.array([s.lookup[r['verb']]['class_set'] for r in s.rows])
keep=lab=='s'
assert sum(keep)==125
print('full',Counter(lab),'survivors',Counter(lab[s.surv]),'missing survivor',Counter(lab[s.surv&~s.cit]),'uncited losses',Counter(lab[~s.surv&~s.cit]))
for label in ["s","w"]:
    for g in range(1,7):
        sel=(lab==label)&s.surv&(s.cls==g)
        print(label,g,"cited / survivors",sum(sel&s.cit),sum(sel))
s.spec=['complete',1,4]
print('full panel alternate boundary')
s.fit(84,.04,1350)
print('strong only')
s.surv,s.cit,s.cls,s.x=(u[keep] for u in (s.surv,s.cit,s.cls,s.x))
for year in [1100,1200,1350]:
 for order in [52,84]:s.fit(order,.04,year)
