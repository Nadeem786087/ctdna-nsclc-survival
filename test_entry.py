from entry_analysis import fit_cox,pairs
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(2)
for seed in range(5):
 a=rng.integers(0,8,size=60)
 t=a+rng.integers(1,13,size=60)
 e=rng.random(60)<.65
 x=rng.normal(size=(60,4))
 def objective(b):
    u=x@b
    return .5*b@b+sum(np.log(np.exp(u[(a<d)&(t>=d)]).sum())-u[j] for j,d in enumerate(t) if e[j])
 slow=minimize(objective,np.zeros(4))
 assert np.allclose(fit_cox(x,a,t,e),slow.x,atol=1e-5)
 assert np.array_equal(pairs(a,t,e),np.array([[e[i] and a[j]<t[i]<t[j] for j in range(len(t))] for i in range(len(t))]))
print('Risk sets, comparable pairs and coefficients agree with explicit calculations.')
