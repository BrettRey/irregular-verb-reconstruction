from independent import *
from collections import Counter
rows=[l.split() for l in (D/'simulation.txt').read_text().splitlines() if l.startswith(('center ','exact '))]
assert len(rows)==14 and max(float(r[-1]) for r in rows)<1.e-12
pairs=read('results/zero_paired.csv')
for r in rows:
    for method,j in [('published',2),('discard_zero',5)]:
        item,=[k for k in pairs if k['stratum']=='all' and k['design']==r[0] and k['case']==r[1] and k['first']==method and k['second']=='grouped']
        np.testing.assert_allclose([float(x) for x in r[j:j+3]],[float(item[k]) for k in ['n','rmse_gain','rmse_diff_se']],rtol=0,atol=1.e-12)
print('All 28 paired sample sizes, RMSE gains and Monte Carlo errors agree.')
print('wins',sum(float(r[3])>0 for r in rows),sum(float(r[6])>0 for r in rows),'worst absolute fitted difference',max(float(r[-1]) for r in rows))
