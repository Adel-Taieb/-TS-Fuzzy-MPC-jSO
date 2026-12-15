"""Offline numerical verification of the terminal ingredients (Section 6 of the paper).
Usage:  python3 verify_terminal_ingredients.py path/to/full.mat
Needs numpy and scipy only. Solves   max logdet X   s.t. the LMIs of Section 6.1 with a log-barrier method
(a certified SDP solver, e.g. YALMIP+SeDuMi in lmi_terminal_design.m, is the reference), then runs the checks."""
import sys, numpy as np, scipy.io as sio, scipy.linalg as sl, scipy.optimize as so
mdl = sio.loadmat(sys.argv[1], squeeze_me=True, struct_as_record=False)['mdl']
n, m, c = 6, 2, int(mdl.c); ys, us = float(mdl.ys), float(mdl.us); Np, Nu = 20, 3
def mats(T):
    A1=np.array([[T[0,0],T[2,0]],[T[0,1],T[2,1]]]);A2=np.array([[T[1,0],T[3,0]],[T[1,1],T[3,1]]])
    B1=np.array([[T[4,0],T[6,0]],[T[4,1],T[6,1]]]);B2=np.array([[T[5,0],T[7,0]],[T[5,1],T[7,1]]]);return A1,A2,B1,B2,T[8,:]
Ai,Bi,ci=[],[],[]
for i in range(c):
    A1,A2,B1,B2,cc=mats(mdl.Theta[:,:,i]);A=np.zeros((n,n));A[:2,:2]=A1;A[:2,2:4]=A2;A[:2,4:]=B2;A[2:4,:2]=np.eye(2)
    B=np.zeros((n,m));B[:2]=B1;B[4:]=np.eye(2);Ai.append(A);Bi.append(B);ci.append(cc)
Q=np.diag([1.,1.]);R=np.diag([0.02,0.02]);Qy=np.zeros((n,n));Qy[:2,:2]=Q
Qh=np.diag(np.sqrt(np.diag(Qy)));Rh=np.sqrt(R);E=np.zeros((m,n));E[:,4:]=np.eye(2)
um=np.array([2.3,1.8])/us; dm=np.array([1.,1.])/us        # margins to pump limits [2.5,9] V around (4.8,4.3) V; |du|<=1 V
iu=np.tril_indices(n)
def symX(v): X=np.zeros((n,n));X[iu]=v;return X+X.T-np.diag(np.diag(X))
def Xi(X,Y,i):
    F=Ai[i]@X+Bi[i]@Y;Z=np.zeros;G=Rh@(Y-E@X)
    return np.block([[X,F.T,(Qh@F).T,G.T],[F,X,Z((n,n)),Z((n,m))],[Qh@F,Z((n,n)),np.eye(n),Z((n,m))],[G,Z((m,n)),Z((m,n)),np.eye(m)]])
def blocks(X,Y):
    L=[Xi(X,Y,i) for i in range(c)]
    for r in range(m):
        L.append(np.block([[np.array([[um[r]**2]]),Y[r:r+1]],[Y[r:r+1].T,X]]));g=(Y-E@X)[r:r+1]
        L.append(np.block([[np.array([[dm[r]**2]]),g],[g.T,X]]))
    return L
def lmin(X,Y): return min(np.linalg.eigvalsh((B+B.T)/2).min() for B in blocks(X,Y))
def f(v,t):
    X=symX(v[:21]);Y=v[21:].reshape(m,n);ev=np.linalg.eigvalsh(X)
    if ev.min()<=1e-12: return 1e12
    val=-t*np.sum(np.log(ev))
    for B in blocks(X,Y):
        e=np.linalg.eigvalsh((B+B.T)/2)
        if e.min()<=1e-12: return 1e12
        val-=np.sum(np.log(e))
    return val
# phase I (in P,L coordinates): common Lyapunov function for the four closed-loop vertices, then scale P up until all LMI blocks are strict
Am=sum(Ai)/c;Bm=sum(Bi)/c;Pd=sl.solve_discrete_are(Am,Bm,Qy+1e-3*np.eye(n),R);Ld=-np.linalg.solve(R+Bm.T@Pd@Bm,Bm.T@Pd@Am)
def unP(v):
    S=np.zeros((n,n));S[iu]=v[:21];return S@S.T+1e-9*np.eye(n),v[21:].reshape(m,n)
def Dmat(P,L,i):
    Ac=Ai[i]+Bi[i]@L;M=Ac.T@(P+Qy)@Ac+(L-E).T@R@(L-E)-P;return (M+M.T)/2
def lse(v,t=60.):
    P,L=unP(v);e=np.concatenate([np.linalg.eigvalsh(Dmat(P,L,i)) for i in range(c)]);return np.log(np.sum(np.exp(t*(e-e.max()))))/t+e.max()
v=np.concatenate([np.linalg.cholesky(3*Pd)[iu],Ld.ravel()])
class _Stop(Exception): pass
last={'v':v}
def cb(xk):
    last['v']=xk.copy();P_,L_=unP(xk)
    if max(np.linalg.eigvalsh(Dmat(P_,L_,i)).max() for i in range(c))<-1e-2: raise _Stop
try: so.minimize(lse,v,method='BFGS',callback=cb,options={'maxiter':3000,'gtol':1e-9})
except _Stop: pass
v=last['v'];P1,L1=unP(v);ok=False
for s_ in np.logspace(-1,3,400):
    X=np.linalg.inv(s_*P1);Y=L1@X
    if lmin(X,Y)>1e-10: ok=True;break
assert ok,'phase I failed (no strictly feasible point found)'
v=np.concatenate([X[iu],Y.ravel()])
for t in (0.0,0.01,0.1,0.3,1,3,10,30,100,300):
    for rep in range(6):                      # restarted BFGS (resets the curvature estimate)
        f0=f(v,t);v=so.minimize(f,v,args=(t,),method='BFGS',options={'maxiter':6000,'gtol':1e-9}).x
        if f0-f(v,t)<1e-6*abs(f0): break
X=symX(v[:21]);Y=v[21:].reshape(m,n);P=np.linalg.inv(X);L=Y@P
print('SDP: logdet X=%.3f, min eig of all LMI blocks=%.2e, trace P=%.1f'%(np.linalg.slogdet(X)[1],lmin(X,Y),np.trace(P)))
print('Omega={x^T P x<=1}: max output deviation [mm] =',np.round(np.sqrt(np.diag(X)[:2])*ys*1000,1))
print('vertex spectral radius of A_i+B_i L:',[round(max(abs(np.linalg.eigvals(Ai[i]+Bi[i]@L))),3) for i in range(c)],
      ' open loop:',[round(max(abs(np.linalg.eigvals(Ai[i]))),3) for i in range(c)])
rng=np.random.default_rng(0);worst=-1e9
for _ in range(30000):
    w=rng.dirichlet(np.ones(c)*rng.choice([0.2,1,5]));Acl=sum(w[i]*(Ai[i]+Bi[i]@L) for i in range(c))
    M=Acl.T@(P+Qy)@Acl+(L-E).T@R@(L-E)-P;worst=max(worst,np.linalg.eigvalsh((M+M.T)/2).max())
print('decrease matrix, 30000 random convex weights: max eigenvalue = %.2e (must be <0)'%worst)
# premise-dependent weights along predicted trajectories + shifted-candidate inequality (Prop. 1)
V,Ag,eta=mdl.V,mdl.A,float(mdl.eta);yr=np.array([0.25,0.20])/ys
def w_of(x):
    z=(yr+x[:2])*ys;d2=np.array([(z-V[i])@Ag[:,:,i]@(z-V[i]) for i in range(c)])
    mu=1/np.sum((d2[:,None]/d2[None,:])**(1/(eta-1)),axis=1);return mu/mu.sum()
def step(x,u): w=w_of(x);return sum(w[i]*(Ai[i]@x+Bi[i]@u) for i in range(c))
def cost(x0,dU,law_cost=True,Pm=P,Lm=L):
    x=x0.copy();J=0.
    for j in range(Np):
        u=x[4:]+dU[j] if j<Nu else Lm@x
        du=u-x[4:];J+=(du@R@du if (j<Nu or law_cost) else 0.);x=step(x,u);J+=x[:2]@Q@x[:2]
    return J+x@Pm@x,x
bad=tot=0;gmax=-1e9
for _ in range(4000):
    x0=rng.normal(size=6)*rng.uniform(0,0.08);x0[4:]=rng.normal(size=2)*0.03;dU=rng.normal(size=(Nu,2))*rng.uniform(0,0.03)
    J,xN=cost(x0,dU)
    if xN@P@xN>1: continue
    x1=step(x0,x0[4:]+dU[0]);l=x1[:2]@Q@x1[:2]+dU[0]@R@dU[0];x=x0.copy()
    for j in range(Nu): x=step(x,x[4:]+dU[j])
    dU2=np.vstack([dU[1:],(L-E)@x]);J2,xN2=cost(x1,dU2);g=J2-(J-l);gmax=max(gmax,g);bad+=g>1e-9;tot+=1
print('shifted-candidate decrease J_shift <= J - l: %d candidates, %d violations, max gap %.2e'%(tot,bad,gmax))
# counter-test: same P, L but increments generated by the terminal law NOT penalised in J (as in the basic cost (7))
bad2=tot2=0
for _ in range(4000):
    x0=rng.normal(size=6)*rng.uniform(0,0.08);x0[4:]=rng.normal(size=2)*0.03;dU=rng.normal(size=(Nu,2))*rng.uniform(0,0.03)
    J,xN=cost(x0,dU,law_cost=False)
    if xN@P@xN>1: continue
    x1=step(x0,x0[4:]+dU[0]);l=x1[:2]@Q@x1[:2]+dU[0]@R@dU[0];x=x0.copy()
    for j in range(Nu): x=step(x,x[4:]+dU[j])
    dU2=np.vstack([dU[1:],(L-E)@x]);J2,xN2=cost(x1,dU2,law_cost=False);tot2+=1;bad2+=(J2-(J-l))>1e-9
print('counter-test (law increments not penalised): %d candidates, %d violations of J_shift <= J - l'%(tot2,bad2))
# assumption A1 (common equilibrium) and resulting offset
I2=np.eye(2);ur=[]
for i in range(c):
    B=Bi[i][:2]+Ai[i][:2,4:];ur.append(np.linalg.solve(B,(I2-Ai[i][:2,:2]-Ai[i][:2,2:4])@yr-ci[i]))
ur=np.array(ur);print('equilibrium pump voltages per rule [V]:\n',np.round(ur*us,2),'\n spread per pump [V]:',np.round((ur.max(0)-ur.min(0))*us,2))
um_=ur.mean(0);xr=np.concatenate([yr,yr,um_]);dres=[]
for i in range(c):
    c6=np.zeros(n);c6[:2]=ci[i];dres.append(Ai[i]@xr+Bi[i]@um_+c6-xr)
off=[np.abs(np.linalg.solve(np.eye(n)-(Ai[i]+Bi[i]@L),dres[i])[:2])*ys*1000 for i in range(c)]
print('steady output offset per frozen rule [mm]:',np.round(off,1).tolist())
mx=np.zeros(2)
for _ in range(300):
    x=np.zeros(n)
    for k in range(500):
        w=rng.dirichlet(np.ones(c)*0.3);x=sum(w[i]*(Ai[i]+Bi[i]@L) for i in range(c))@x+sum(w[i]*dres[i] for i in range(c))
        if k>300: mx=np.maximum(mx,np.abs(x[:2])*ys*1000)
print('random rule switching, max |output deviation| [mm]:',np.round(mx,1))
np.savez('terminal_design.npz',P=P,L=L)
