"""Reconcile stated comparisons on saved estimates, including a common set for all three."""
from pathlib import Path
import numpy as np
base=Path(__file__).resolve().parents[1]
print('generator setting beta matched_n [regression_minus_full_matched, incomplete_minus_full_all, regression_minus_incomplete_matched, incomplete_minus_full_matched]')
out=[]
for gen in ['exact','center']:
    for i in range(7):
        z=np.load(base/f'results/zero_{gen}_{i}.npz')
        true=z['truth'][0]
        r,s,t=[z[k]-true for k in ['published','discard_zero','grouped']]
        ok=np.isfinite(r)
        assert all(np.isfinite(t)) and all(np.isfinite(s))
        def rms(x):return np.sqrt((x**2).mean())
        gain=rms(r[ok])-rms(t[ok])
        retained=rms(s)-rms(t)
        joint=rms(r[ok])-rms(s[ok])
        partial=rms(s[ok])-rms(t[ok])
        assert abs(gain-joint-partial)<1.e-10
        out.append([gain,retained,joint,partial])
        print(gen,i,true,ok.sum(),np.round(out[-1],6))
np.testing.assert_array_equal((np.array(out)>0).sum(0),[14,8,14,8])
print('gains >0 (all, retention, incomplete on matched, retention on matched)',(np.array(out)>0).sum(0))
