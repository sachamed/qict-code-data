"""Independent finite-dimensional checks for mathematically stated auxiliary results.
This does not construct the full interacting QICT BCC operator or physical lepton poles.
"""
import json
import numpy as np
from scipy.linalg import expm

res={}
gamma5=np.diag([1,1,-1,-1]).astype(complex)
rs=np.random.default_rng(137)
X=rs.normal(size=(4,4))+1j*rs.normal(size=(4,4))
H=(X+X.conj().T)/2
lam,V=np.linalg.eigh(H)
sgn=V@np.diag(np.sign(lam))@V.conj().T
D=np.eye(4)+gamma5@sgn
res['Ginsparg_Wilson_residual']=float(np.linalg.norm(gamma5@D+D@gamma5-D@gamma5@D,ord=2))
assert res['Ginsparg_Wilson_residual']<1e-12
P=(np.eye(4)-sgn)/2
res['projector_idempotency']=float(np.linalg.norm(P@P-P))
assert res['projector_idempotency']<1e-12

# Kato transport in the exactly rotating rank-one projector family.
theta=0.37
J=np.array([[0.,-1.],[1.,0.]])
Q=expm(theta*J)
P0=np.diag([1.,0.])
Pt=Q@P0@Q.T
res['Kato_intertwining']=float(np.linalg.norm(Pt@Q-Q@P0))
assert res['Kato_intertwining']<1e-12

# Indefinite mirror block: norm estimate does not assume positivity.
M=np.diag([3.,-5.])
B=np.array([[0.5,0.2],[-0.1,0.6]])
E=0.9
b=np.linalg.norm(B,2)
term=B@np.linalg.inv(M-E*np.eye(2))@B.T
res['mirror_bound_actual']=float(np.linalg.norm(term,2))
res['mirror_bound_ceiling']=float(b*b/(3-abs(E)))
assert res['mirror_bound_actual']<=res['mirror_bound_ceiling']+1e-12
assert np.linalg.eigvalsh(term).min()<0, 'Indefinite block should not be assumed positive'

# Constructive finite-cover example H(x)=diag(2+x,-3), x in [0,1].
xs=np.linspace(0,1,11)
g=min(min(abs(2+x),3) for x in xs)
L=1.; eps=0.05
lower=g-L*eps
res['finite_cover_lower_bound']=float(lower)
assert lower>0

# Exact identity: disjoint supports with the same Fourier moments through order eight.
n=20
j=np.arange(n)
th=2*np.pi*j/n
v=np.cos(9*th)
w_p=(1+v)/n
w_m=(1-v)/n
z=np.exp(1j*th)
assert min(w_p.min(),w_m.min())>-1e-14
assert abs(w_p.sum()-1)<1e-12 and abs(w_m.sum()-1)<1e-12
err=max(abs(np.sum((w_p-w_m)*z**k)) for k in range(-8,9))
res['eight_moment_equality_residual']=float(err)
res['supports_differ']=bool(np.any((w_p<1e-12)!=(w_m<1e-12)))
assert err<1e-12 and res['supports_differ']

res['mixed_SU3_anomaly']=int(2*1-4+2)
res['mixed_SU2_anomaly']=int(3*1-3)
res['gravitational_U1_anomaly']=int(6+3*(-4)+3*2+2*(-3)+6)
res['cubic_U1_anomaly']=int(6+3*(-4)**3+3*2**3+2*(-3)**3+6**3)
assert all(res[k]==0 for k in ['mixed_SU3_anomaly','mixed_SU2_anomaly','gravitational_U1_anomaly','cubic_U1_anomaly'])
res['status']='PASS — synthetic and algebraic tests only'
print(json.dumps(res,indent=2))
with open('verify_unified_chiral_results.json','w') as f: json.dump(res,f,indent=2)
