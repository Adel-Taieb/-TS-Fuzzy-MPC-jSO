import sys;  import scipy.io as sio, numpy as np, math, os
from scipy.stats import rankdata
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
W='/home/claude/w/new/'; OUT='/home/claude/afmpc_mimo/paper/'
os.makedirs(OUT+'results',exist_ok=True); os.makedirs(OUT+'figs',exist_ok=True)
L=lambda f:sio.loadmat(W+f,squeeze_me=True,struct_as_record=False)
m=L('full.mat'); B,R,rv=m['B'],m['RES'],m['rv']
def mwu(a,b):
    n1,n2=len(a),len(b);x=np.r_[a,b];r=rankdata(x);U=r[:n1].sum()-n1*(n1+1)/2;mu=n1*n2/2
    t=np.unique(x,return_counts=True)[1];n=n1+n2
    s=math.sqrt(n1*n2/12*((n+1)-(t**3-t).sum()/(n*(n-1))));return math.erfc((abs(U-mu)-.5)/s/math.sqrt(2))
esc=lambda s:s.replace('_','\\_').replace('&','\\&')
# ---- tab_ranks
na=len(B.algs);nd=len(B.dims);grp=list(B.group)
f=open(OUT+'results/tab_ranks.tex','w')
f.write('\\begin{table}[t]\\centering\\small\n\\caption{Mean rank over %d functions (lower is better), Friedman $p$-value, and number of functions where the proposed method is significantly better/equal/worse (rank-sum test, 5\\%%); %d runs per function.}\n\\label{tab:ranks}\n'%(len(B.ids),B.nRuns))
f.write('\\begin{tabular}{ll%s}\\toprule\nAlgorithm & Group'%('cc'*nd))
for d in range(nd): f.write(' & rank $D{=}%d$ & $+/{=}/{-}$ $D{=}%d$'%(B.dims[d],B.dims[d]))
f.write(' \\\\ \\midrule\n')
for a in range(na):
    f.write('%s & %s'%(B.algs[a],grp[a]))
    for d in range(nd):
        rk='%.2f'%B.rank[d][a]
        if B.rank[d][a]==min(B.rank[d]): rk='\\textbf{%s}'%rk
        if a<na-1: w=B.wil[d][a];f.write(' & %s & %d/%d/%d'%(rk,w[0],w[1],w[2]))
        else: f.write(' & %s & --'%rk)
    f.write(' \\\\\n')
f.write('\\midrule\nFriedman $p$ &')
for d in range(nd): f.write(' & %.1e & '%B.friedman_p[d])
f.write(' \\\\\n\\bottomrule\\end{tabular}\\end{table}\n');f.close()
# ---- tab_benchmark
f=open(OUT+'results/tab_benchmark.tex','w')
for d in range(nd):
    f.write('\\begin{table*}[t]\\centering\\scriptsize\n\\caption{Mean error $f-f^\\star$ over %d runs, $D=%d$, budget $%d\\,D$ evaluations (best per row in bold).}\n\\label{tab:bench%d}\n\\resizebox{\\textwidth}{!}{\\begin{tabular}{l%s}\\toprule\nFunction'%(B.nRuns,B.dims[d],B.nfeFactor,B.dims[d],'c'*na))
    for a in B.algs: f.write(' & %s'%a)
    f.write(' \\\\ \\midrule\n')
    for q in range(len(B.ids)):
        row=B.mean[d][q,:]; f.write(esc(B.fname[q]))
        for a in range(na):
            t='%.2e'%row[a] if row[a]>0 else '0'
            if row[a]==row.min(): t='\\textbf{%s}'%t
            f.write(' & '+t)
        f.write(' \\\\\n')
    f.write('\\bottomrule\\end{tabular}}\\end{table*}\n')
f.close()
# ---- tab_model
f=open(OUT+'results/tab_model.tex','w')
f.write('\\begin{tabular}{lcccccc}\\toprule\n & \\multicolumn{2}{c}{$h=1$} & \\multicolumn{2}{c}{$h=10$} & \\multicolumn{2}{c}{$h=20$}\\\\\n & $h_1$ & $h_2$ & $h_1$ & $h_2$ & $h_1$ & $h_2$\\\\\\midrule\n')
for nm,k in (('Linear ARX','LIN'),('FCM-TS','FCM'),('GK-TS (proposed)','GK')):
    r=1e3*np.asarray(getattr(rv,k));f.write(nm+''.join(' & %.2f & %.2f'%(r[i,0],r[i,1]) for i in (0,9,19))+' \\\\\n')
f.write('\\bottomrule\\end{tabular}\n');f.close()
print('model rmse mm',{k:np.round(1e3*np.asarray(getattr(rv,k))[[0,9,19]],2).tolist() for k in ('LIN','FCM','GK')})
# ---- tab_mpc
ns=3;nm=len(R.names)
def agg(s,q,fn): return np.array([np.sum(getattr(e,fn)) for e in R.metrics[s,q]])
f=open(OUT+'results/tab_mpc.tex','w')
f.write('\\begin{table*}[t]\\centering\\scriptsize\n\\caption{Closed-loop indicators (mean over %d noise seeds, $600$ s): IAE summed over both outputs [m\\,s], pump-increment RMSI [V] (mean of the two pumps), and computation time per step (median / 95th percentile, ms, pooled over scenarios; one seed). The SQP reference is not ranked: it fails in S2 (see text).}\n\\label{tab:mpc1}\\label{tab:mpc2}\\label{tab:mpc3}\n\\resizebox{\\textwidth}{!}{\\begin{tabular}{l ccc ccc cc}\\toprule\n & \\multicolumn{3}{c}{IAE} & \\multicolumn{3}{c}{RMSI} & \\multicolumn{2}{c}{$T_c$ [ms]}\\\\\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-9}\nMethod & S1 & S2 & S3 & S1 & S2 & S3 & median & p95\\\\\\midrule\n'%len(R.metrics[0,0]))
best=[min(np.mean(agg(s,q,'IAE')) for q in range(nm-1)) for s in range(ns)]
for q in range(nm):
    tc=np.concatenate([1e3*np.asarray(R.traj[s,q].Tc) for s in range(ns)])
    cells=[]
    for s in range(ns):
        v=np.mean(agg(s,q,'IAE'));t='%.2f'%v
        if q<nm-1 and abs(v-best[s])<1e-12: t='\\textbf{%s}'%t
        cells.append(t)
    cells+=['%.2f'%(np.mean(agg(s,q,'RMSI'))/2) for s in range(ns)]   # mt.RMSI is per pump: average the two pumps
    cells+=['%.0f'%np.median(tc),'%.0f'%np.percentile(tc,95)]
    f.write(esc(R.names[q])+' & '+' & '.join(cells)+' \\\\\n')
f.write('\\bottomrule\\end{tabular}}\\end{table*}\n');f.close()
# ---- figures
c7=plt.cm.tab10(np.arange(7))
for s in range(3):
    fig,ax=plt.subplots(3,2,figsize=(8.2,6.4))
    for q in range(nm):
        tr=R.traj[s,q];ls='-' if q<7 else '--';c=c7[q%7]
        for ch in range(2):
            ax[0,ch].plot(tr.Y[:,ch],color=c,ls=ls,lw=.8);ax[1,ch].plot(tr.U[:,ch],color=c,ls=ls,lw=.8)
        ax[2,0].plot(1e3*np.asarray(tr.Tc),color=c,ls=ls,lw=.7)
        ax[2,1].plot([],[],color=c,ls=ls,label=R.names[q])
    for ch in range(2):
        ax[0,ch].plot(R.traj[s,0].ref[:,ch],'k--',lw=1.1);ax[0,ch].set_ylabel('$h_%d$ [m]'%(ch+1));ax[1,ch].set_ylabel('$V_%d$ [V]'%(ch+1))
    ax[2,1].plot([],[],'k--',label='reference');ax[2,1].legend(loc='center',frameon=False,fontsize=7,ncol=1);ax[2,1].axis('off')
    ax[2,0].axhline(500,color='k',ls=':',lw=.8);ax[2,0].text(595,520,'$0.5\\,T_s$',ha='right',fontsize=7)
    ax[2,0].set_ylim(0,1000);ax[2,0].set_ylabel('$T_c$ [ms]');ax[2,0].set_xlabel('t [s]')
    for a in ax.ravel(): a.grid(alpha=.3);a.tick_params(labelsize=7)
    fig.tight_layout();fig.savefig(OUT+'figs/closed_loop_S%d.pdf'%(s+1));plt.close(fig)
# ---- ablation
AB=L('abl.mat')['AB']
names=['TS + adaptation (full)','TS, frozen','linear + adaptation','linear, frozen','decentralised + adaptation','decentralised, frozen']
IAE=np.array(AB.IAE);RM=np.array(AB.RMSI);IAEd=np.array(AB.IAEd)
f=open(OUT+'results/tab_ablation.tex','w')
f.write('\\begin{table}[t]\\centering\\small\n\\caption{Ablation (solver L-SHADE--PSOCS with warm start, %d paired noise seeds, $600$ s): IAE summed over both outputs [m\\,s], mean (std), and Wilcoxon rank-sum $p$ against the full model. RMSI is the pump-increment RMSI [V] in S3.}\n\\label{tab:ablation}\n\\begin{tabular}{lcccc}\\toprule\nVariant & S1 & S2 & S3 & RMSI\\\\\\midrule\n'%10)
for q in range(6):
    cells=[]
    for s in range(3):
        a=IAE[s,q];t='%.2f (%.2f)'%(a.mean(),a.std(ddof=1))
        if q: p=mwu(a,IAE[s,0]);t+=', $p$=%.0e'%p if p<.05 else ', n.s.'
        cells.append(t)
    f.write(names[q]+' & '+' & '.join(cells)+' & %.2f \\\\\n'%RM[2,q].mean())
f.write('\\bottomrule\\end{tabular}\\end{table}\n');f.close()
print('ablation mean IAE\n',np.round(IAE.mean(2),2))
print('rel gains: adapt TS',np.round(100*(IAE[:,1].mean(1)-IAE[:,0].mean(1))/IAE[:,1].mean(1),1),'TS vs lin(adapt)',np.round(100*(IAE[:,2].mean(1)-IAE[:,0].mean(1))/IAE[:,2].mean(1),1),'MIMO vs dec(adapt)',np.round(100*(IAE[:,4].mean(1)-IAE[:,0].mean(1))/IAE[:,4].mean(1),1))
print('ranks D10',dict(zip(B.algs,np.round(B.rank[0],2))));

# ---- sensitivity
S=L('sens.mat')['SE'];ns=len(S.scen)
f=open(OUT+'results/tab_sensitivity.tex','w')
f.write('\\begin{table}[t]\\centering\\small\n\\caption{Sensitivity (L-SHADE--PSOCS, warm start, %d noise seeds, one parameter varied at a time): IAE summed over both outputs [m\\,s], pump-increment RMSI [V] (mean of the two pumps), computation time median/95th percentile [ms]. Defaults in bold: $R=0.02$, $N_u=3$, $N_p=20$, NFE$=800$, $c=4$.}\n\\label{tab:sens}\n'%S.nRuns)
f.write('\\resizebox{\\linewidth}{!}{\\begin{tabular}{l%s}\\toprule\nConfiguration'%('c'*(2*ns+1)))
for sc in S.scen: t=sc.split(':')[0]; f.write(' & IAE %s & RMSI %s'%(t,t))
f.write(' & $T_c$ med/p95 \\\\ \\midrule\n')
dflt={'R':0.02,'Nu':3,'Np':20,'NFE':800,'c':4}
for k,n in enumerate(S.names):
    if k and S.group[k]!=S.group[k-1]: f.write('\\midrule\n')
    nm=n.replace('=','$=$')
    if abs(S.value[k]-dflt[S.group[k]])<1e-12: nm='\\textbf{%s}'%nm
    f.write(nm)
    for si in range(ns): f.write(' & %.2f & %.2f'%(S.IAE[k,si].mean(),S.RMSI[k,si].mean()))
    f.write(' & %.0f / %.0f \\\\\n'%(1e3*S.Tmed[k].mean(),1e3*S.Tp95[k].mean()))
f.write('\\bottomrule\\end{tabular}}\\end{table}\n');f.close()

# ---- tab_mpc from the 10-seed run (overwrites the 3-seed table)
from scipy.stats import rankdata, chi2
class an10: pass
an10.mwu=mwu;an10.names=list(R.names);an10.nm=len(an10.names);an10.D=[R]*3
nm10=an10.nm;I=np.zeros((3,nm10,10));RM=I.copy();T95=I.copy()
for s_ in range(3):
    for q_ in range(nm10):
        for r_,e_ in enumerate(R.metrics[s_,q_]):
            I[s_,q_,r_]=np.sum(e_.IAE);RM[s_,q_,r_]=np.mean(e_.RMSI);T95[s_,q_,r_]=e_.Tc_p95
an10.ref=an10.names.index('LSHADE-PSOCS (warm)');ref=an10.ref;nms=an10.names
Rk=np.zeros(nm10);bl=0
for s_ in range(3):
    for r_ in range(10): Rk+=rankdata(I[s_,:,r_]);bl+=1
Rk/=bl;chi=12*bl/(nm10*(nm10+1))*((Rk**2).sum()-nm10*(nm10+1)**2/4);pF=chi2.sf(chi,nm10-1)
f=open(OUT+'results/tab_mpc.tex','w')
f.write('\\begin{table*}[t]\\centering\\scriptsize\n\\caption{Closed-loop indicators, %d noise seeds, $600$ s: mean IAE summed over both outputs [m\\,s] ($^\\dagger$: significantly different from L-SHADE--PSOCS (warm), rank-sum test, $5\\%%$), pump-increment RMSI [V] (mean of the two pumps), mean rank of the IAE over the $30$ scenario/seed blocks (Friedman $p=%s$), and computation time per step (median of the first seed / mean $95$th percentile, ms, pooled over scenarios).}\\label{tab:mpc1}\\label{tab:mpc2}\\label{tab:mpc3}\n'%(10,'%.1f\\cdot10^{%d}'%(pF/10**np.floor(np.log10(pF)),int(np.floor(np.log10(pF))))))
f.write('\\resizebox{\\textwidth}{!}{\\begin{tabular}{l ccc ccc c cc}\\toprule\n & \\multicolumn{3}{c}{IAE} & \\multicolumn{3}{c}{RMSI} & & \\multicolumn{2}{c}{$T_c$ [ms]}\\\\\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){9-10}\nMethod & S1 & S2 & S3 & S1 & S2 & S3 & mean rank & median & p95\\\\\\midrule\n')
best=[min(I[s_,q].mean() for q in range(nm10)) for s_ in range(3)]
for q in range(nm10):
    cells=[]
    for s_ in range(3):
        v=I[s_,q].mean();t='%.2f'%v
        if abs(v-best[s_])<1e-12: t='\\textbf{%s}'%t
        if q!=ref and an10.mwu(I[s_,q],I[s_,ref])<.05: t+='$^\\dagger$'
        cells.append(t)
    cells+=['%.2f'%RM[s_,q].mean() for s_ in range(3)]
    tm=np.median(np.concatenate([1e3*np.asarray(R.traj[s_,q].Tc) for s_ in range(3)]))
    cells+=['%.1f'%Rk[q],'%.0f'%tm,'%.0f'%(1e3*T95[:,q].mean())]
    f.write(esc(nms[q])+' & '+' & '.join(cells)+' \\\\\n')
f.write('\\bottomrule\\end{tabular}}\\end{table*}\n');f.close()
print('Friedman p',pF)

# ---- coupling study (kc = multiplier of the T1-T3-T2 link section)
rows=[]
A1=L('abl.mat')['AB']; rows.append((1,np.array(A1.IAE[:,0]),np.array(A1.IAE[:,4]),True))
for kc,fn in ((3,'kc3.mat'),(10,'kc10.mat')):
    Ak=L(fn)['AB']; rows.append((kc,np.array(Ak.IAE[:,0]),np.array(Ak.IAE[:,1]),kc!=10))
f=open(OUT+'results/tab_coupling.tex','w')
f.write('\\begin{table}[t]\\centering\\small\n\\caption{Coupling study: IAE of the coupled TS-MIMO model and of the decentralised model (both adaptive, L-SHADE--PSOCS warm start, $10$ seeds, $600$ s), and relative gain of the coupled model (rank-sum $p$ in brackets), as the section of the tank links is multiplied by $k_c$ ($k_c=1$: bench value). For $k_c=10$ the references of the scenarios cannot be held in steady state within the pump flow range (see text): the row is given for completeness and not interpreted.}\\label{tab:coupling}\n')
f.write('\\resizebox{\\linewidth}{!}{\\begin{tabular}{lcccccc}\\toprule\n$k_c$ & \\multicolumn{2}{c}{S1} & \\multicolumn{2}{c}{S2} & \\multicolumn{2}{c}{S3}\\\\\n & IAE (coupled / decentr.) & gain & IAE & gain & IAE & gain\\\\\\midrule\n')
for kc,x,y,ok in rows:
    f.write('%d%s'%(kc,'' if ok else '$^\\ast$'))
    for s_ in range(3):
        g_=100*(y[s_].mean()-x[s_].mean())/y[s_].mean()
        pv=mwu(x[s_],y[s_]);ps='p<0.001' if pv<1e-3 else 'p=%.3f'%pv
        f.write(' & %.2f / %.2f & $%+.1f\\%%$ (%s)'%(x[s_].mean(),y[s_].mean(),g_,ps))
    f.write(' \\\\\n')
f.write('\\bottomrule\\end{tabular}}\\end{table}\n');f.close()
