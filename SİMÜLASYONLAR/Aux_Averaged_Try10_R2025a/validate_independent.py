"""Independent NumPy/SciPy calculation; MATLAB and PLECS not executed.
Cycle charge via Gauss-Legendre quadrature; MATLAB uses closed-form integrals.
"""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import root
from scipy.linalg import eigvals
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
np.set_printoptions(precision=6)
a=np.array([5,19,15])/97
R=5.661; L=.003265; fs=65000.; T=1/fs
Lb=np.array([15e-6,33e-6]); Rhi=.15; Rlo=.08; fsb=500000.
fb=np.array([4125.,18750.]); beta=1000/fb
en=np.array([34000.,144000.]); nodes,weights=leggauss(16)
def cycle(x,cs,vin,dm=False):
    d=cs if dm else -L/R*np.log1p(-np.clip(cs,0,1)*R/(3*vin))/T
    d=np.clip(d,0,.48)
    ip=vin/R*(-np.expm1(-R*d*T/L))
    rw=np.array([.0076+.013,.130,.410+.350])+.001
    h=(x[:3]+.7-np.array([.013*x[3],0,.35*x[4]]))/a
    g=a*a/rw
    cuts=[0]+sorted(set(float(np.dot(g,np.maximum(hj-h,0))) for hj in h if 0<np.dot(g,np.maximum(hj-h,0))<ip))+[ip]
    q=np.zeros(3); td=0.
    for lo,hi in zip(cuts,cuts[1:]):
        mid=(lo+hi)/2; half=(hi-lo)/2; m=mid+half*nodes
        ac=h<=min(h)+1e-11
        for _ in range(3):
            vr=(mid+np.dot(g[ac],h[ac]))/sum(g[ac])
            nx=vr>=h-1e-10
            if np.array_equal(ac,nx): break
            ac=nx
        vr=(m+np.dot(g[ac],h[ac]))/sum(g[ac])
        ii=np.maximum((vr[:,None]-h[None,:])*a/rw,0)
        q+=L*half*np.sum(weights[:,None]*ii/vr[:,None],axis=0)
        td+=L*half*np.sum(weights/vr)
    return q/T,d,ip,1-d-td/T
def rhs(x,u,dm=False,C1=22e-9,R1=10000.,C9=.5e-6):
    w=u[:14]; cmd=u[14:]; v5=x[1]; v21=x[3]; vi=np.array([v5,v21]); il=x[7:9]
    iLoad=x[11:15]+w[9:13]
    vo=(x[9:11]+.01*(il-iLoad[1:3]))/(1+.01/fb)
    ico=il-iLoad[1:3]-vo/fb
    vk=2.5+x[15]; vr=vk-x[17]; ikr=vr/1250-v5/2500
    ir=(x[17]-x[16])/R1; ibr=(v5-vk-1.2)/120
    if ibr>=.0012: iLed=ibr-.0012
    else: ibr=(v5-vk)/1120; iLed=0.
    ik=ibr-ikr; io=w[4]*min(x[18]/.3,1)*iLed; cr=(x[18]-x[19])/220
    df=np.array([2*np.pi*2500*(np.clip(750*(w[1]-vr),0,5)-x[15]),ir/C9,(ikr-ir)/C1,(.001-io-cr)/1e-11,cr/1e-5])
    vcomp=x[[21,23]]; vz=x[[20,22]]
    ig=.0015*(w[2:4]-beta*vo); iz=(vcomp-vz)/37000
    dc=(ig-iz)/.6e-12; dz=iz/2.7e-9
    db=cmd[1:] if dm else np.clip((cmd[1:]-.25-.089*il)/(3.74+.089*(vi-vo-Rhi*il)/Lb/(2*fsb)),.01,.95)
    ib=db*il
    Id,d,ip,idle=cycle(x[[0,3,5,6,14]]+np.array([0,0,0,0,w[12]]),cmd[0],w[0],dm)
    vp=x[0]+.013*(Id[0]-x[6]); va=x[5]+.35*(Id[2]-iLoad[3])
    post=(v5-x[2])/.05; ic21=(v21-x[4])/.074
    dil=(db*vi-vo-(Rlo+(Rhi-Rlo)*db)*il)/Lb
    vcpl=np.r_[v5,vo,va]; it=w[5:9]*np.maximum(vcpl,0)/np.maximum(vcpl,2)**2
    dx=np.r_[(Id[0]-x[6])/.001,(x[6]-post-iLoad[0]-ib[0]-v5/en[0]-ibr-(v5-vr)/2500)/22e-6, post/220e-6,
         (Id[1]-ic21-ib[1]-v21/en[1]-w[13])/22e-6, ic21/100e-6, (Id[2]-iLoad[3])/47e-6, (vp-v5)/4.7e-6,
         dil,ico/22e-6,(it-x[11:15])/1e-5,df,dz[0],dc[0],dz[1],dc[1]]
    y=np.r_[v5,vo,va,v21,vp,il,d,db,np.clip((x[18]-1.4)/3,0,1),vcomp,x[18],ip,ib,iLed,ik,vr]
    return dx,y,(Id,idle)
def op(ctr,vin=325.,ratio=1.):
    P=np.array([2.,2.,2.,.316])*ratio; w=np.r_[vin,2.5,.8,.8,ctr,P,np.zeros(5)]
    br=.001/ctr+.0012; v5=(750*2.5+2.5+1.2+120*br)/(1+750/2); va=v5-2.5-1.2-120*br
    vc=2.5+va-v5/2; vo=.8/beta
    def Rfun(z,full=False):
        v21,vaux,cs=z; vi=np.array([v5,v21]); vv=np.r_[v5,vo,vaux]
        ic=P/vv; il=ic[1:3]+vo/fb
        db=(vo+Rlo*il)/(vi-(Rhi-Rlo)*il)
        vb=.25+.089*(il+(vi-vo-Rhi*il)/Lb*db/(2*fsb))+3.74*db
        i5=ic[0]+db[0]*il[0]+v5/en[0]+br+v5/5000
        i21=db[1]*il[1]+v21/en[1]; cf=1.4+3*cs
        x=np.r_[v5,v5,v5,v21,v21,vaux,i5,il,vo,ic,va,vc,vc,cf,cf,vb[0],vb[0],vb[1],vb[1]]
        u=np.r_[w,cs,vb]
        dx,y,(Id,idle)=rhs(x,u)
        res=(Id-np.r_[i5,i21,ic[3]])/np.maximum(np.r_[i5,i21,ic[3]],.005)
        return (x,u,y,idle,dx) if full else res
    sol=root(Rfun,[21,16.5,.8],tol=1e-11)
    assert sol.success or np.linalg.norm(sol.fun)<1e-9,sol
    x,u,y,idle,dx=Rfun(sol.x,True)
    assert np.max(np.abs(dx))<.05,(ctr,dx)
    assert idle>0 and 0<u[14]<1 and np.all(u[15:]<4)
    return x,u,y,idle
def lin(x,u,**kw):
    s=np.maximum(abs(x),.05); us=np.maximum(abs(u),.01); A=np.zeros((24,24)); B=np.zeros((24,17)); C=np.zeros((21,24)); D=np.zeros((21,17))
    for i,si in enumerate(s):
        e=np.zeros(24); h=1e-5*si;e[i]=h
        fp,yp,_=rhs(x+e,u,**kw); fm,ym,_=rhs(x-e,u,**kw)
        A[:,i]=(fp-fm)/(2*h)/s*si;C[:,i]=(yp-ym)/(2*h)*si
    for i,si in enumerate(us):
        e=np.zeros(17);h=1e-5*si;e[i]=h
        fp,yp,_=rhs(x,u+e,**kw);fm,ym,_=rhs(x,u-e,**kw)
        B[:,i]=(fp-fm)/(2*h)/s;D[:,i]=(yp-ym)/(2*h)
    return A,B,C,D
def close(A,B,C,D,mask):
    Q=np.diag(mask); F=Q@C[11:14,:]; H=Q@D[11:14,:]
    return A+B[:,14:]@F,B+B[:,14:]@H,C+D[:,14:]@F,D+D[:,14:]@H
def crossings(A,B,C,D,lo,hi):
    ff=np.geomspace(lo,hi,1500)
    def H(f): return complex((C@np.linalg.solve(2j*np.pi*f*np.eye(A.shape[0])-A,B)+D).item())
    hh=np.array([H(f) for f in ff]); mag=20*np.log10(np.abs(hh)); phase=np.unwrap(np.angle(hh))*180/np.pi
    results=[]
    for i in np.where(mag[:-1]*mag[1:]<=0)[0]:
        f=brentq(lambda f:abs(H(f))-1,ff[i],ff[i+1]); ph=np.interp(np.log(f),np.log(ff),phase)
        # phase branch closest to -180; match MATLAB signed PM conventional.
        pm=(ph+360)%360-180 if ph<-180 else ph+180
        results.append([float(f),float(ph),float(pm)])
    return results
out=[]
for ctr in [.5,1.25,6.]:
    x,u,y,idle=op(ctr); A,B,C,D=lin(x,u)
    Ac,Bc,Cc,Dc=close(A,B,C,D,[1,1,1]); poles=eigvals(Ac)
    print('CTR',ctr,'rails',y[:5],'Duty',y[8:11],'idle',idle,'CS,COMP',u[14:],'maxpole',max(poles.real))
    row=dict(CTR=ctr,rail_V=y[:5].tolist(),duty=y[8:11].tolist(),idle=idle,cmd=u[14:].tolist(),max_real_pole=max(poles.real),full_poles=[[float(p.real),float(p.imag)] for p in poles])
    loops=[]
    for k in range(3):
        mask=np.ones(3);mask[k]=0; aa,bb,cc,dd=close(A,B,C,D,mask)
        lc=crossings(aa,bb[:,[14+k]],-cc[[11+k],:],-dd[np.ix_([11+k],[14+k])],1,6500.)
        print('  loop',k,lc)
        loops.append(lc)
    row['coupled_crossings_Hz_phase_deg_PM_deg']=loops
    local=[]
    for k in range(2):
        ix=[7+k,9+k,12+k,20+2*k,21+2*k]; j=k+1
        lc=crossings(A[np.ix_(ix,ix)],B[np.ix_(ix,[14+j])],-C[np.ix_([11+j],ix)],-D[np.ix_([11+j],[14+j])],1,50000.)
        print('  local',k,lc)
        local.append(lc)
    row['stiff_buck_crossings_Hz_phase_deg_PM_deg']=local;out.append(row)
# Independent check intentionally does not imply validation against PLECS waveforms.
Path(__file__).with_name('independent_validation.json').write_text(json.dumps(out,indent=2))
# Compensation comparison diagnoses qualitative improvement (same exact OP).
for c in [1e-9,22e-9]:
    x,u,y,idle=op(6.); A,B,C,D=lin(x,u,C1=c); poles=eigvals(close(A,B,C,D,[1,1,1])[0])
    print('CTR6 C1=',c,'dominant',sorted(poles,key=lambda z:z.real,reverse=True)[:5])

# Independently obtain local sampled-data models by direct finite difference of
# the periodic open event-to-event map; not the analytic saltation expression.
from scipy.linalg import expm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
def sampled(k,x,u,y):
    vi=y[[0,4][k]]; vo=y[k+1]; P=u[6+k]; G=1/fb[k]; Lb1=Lb[k]; b=beta[k]; Tb=2e-6
    cv=np.array([.01,1.,-.01,0,0])/(1+.01*G)
    e=np.eye(5)
    def aff(on):
        A=np.zeros((5,5));g=np.zeros(5)
        A[0]=(-cv-(.15 if on else .08)*e[0])/Lb1;g[0]=vi/Lb1 if on else 0
        A[1]=(e[0]-e[2]-G*cv)/22e-6
        A[2]=(-P/vo**2*cv-e[2])/1e-5;g[2]=2*P/vo/1e-5
        A[3]=(e[4]-e[3])/(37000*2.7e-9)
        A[4]=(-.0015*b*cv-(e[4]-e[3])/37000)/.6e-12;g[4]=.0015*.8/.6e-12
        M=np.zeros((6,6));M[:5,:5]=A;M[:5,5]=g
        return M
    M1,M2=aff(True),aff(False)
    def flow(M,t,x):
        F=expm(M*t);return F[:5,:5]@x+F[:5,5]
    est=np.r_[x[7+k],x[9+k],x[12+k],x[20+2*k],x[21+2*k]]
    scale=np.maximum(abs(est),.1)
    def residual(z,full=False):
        x0=z[:5]*scale;d=z[5];x1=flow(M1,Tb*d,x0);x2=flow(M2,Tb*(1-d),x1)
        r=np.r_[(x2-x0)/scale,(.25+.089*x1[0]+3.74*d-x1[4])]
        return (x0,x1,d) if full else r
    sol=root(residual,np.r_[est/scale,y[9+k]],tol=1e-10)
    assert np.max(abs(sol.fun))<1e-8
    x0,x1,d=residual(sol.x,True)
    def eventmap(z,q=None):
        def event(d):
            xx=flow(M1,Tb*d,z)
            return .25+.089*xx[0]+3.74*d-(xx[4] if q is None else q)
        d=brentq(event,.01,.95,xtol=1e-14)
        xx=flow(M1,Tb*d,z)
        return flow(M2,Tb*(1-d),xx),xx[4]
    q=x1[4]; AA=np.zeros((5,5)); BB=np.zeros((5,1));CC=np.zeros((1,5)); DD=np.zeros((1,1)); Acl2=np.zeros((5,5))
    for j in range(5):
        h=1e-5*scale[j]; ez=np.zeros(5);ez[j]=h
        zp,yp=eventmap(x0+ez,q);zm,ym=eventmap(x0-ez,q)
        AA[:,j]=(zp-zm)/(2*h);CC[0,j]=(yp-ym)/(2*h)
        Acl2[:,j]=(eventmap(x0+ez)[0]-eventmap(x0-ez)[0])/(2*h)
    h=1e-5*q;zp,yp=eventmap(x0,q+h);zm,ym=eventmap(x0,q-h)
    BB[:,0]=(zp-zm)/(2*h);DD[0,0]=(yp-ym)/(2*h)
    Acl=AA+BB@CC/(1-DD[0,0])
    assert np.max(abs(Acl-Acl2))<1e-5
    def H(f):return -(CC@np.linalg.solve(np.exp(2j*np.pi*f*Tb)*np.eye(5)-AA,BB)+DD).item()
    ff=np.geomspace(1,50000,1500); hh=np.array([H(f) for f in ff]);mag=20*np.log10(abs(hh));ph=np.unwrap(np.angle(hh))*180/np.pi
    cr=[]
    for i in np.where(mag[:-1]*mag[1:]<=0)[0]:
        fc=brentq(lambda f:abs(H(f))-1,ff[i],ff[i+1]); pp=np.interp(np.log(fc),np.log(ff),ph)
        cr.append([float(fc),float(pp),float(pp%360-180)])
    z=eigvals(Acl); assert np.max(abs(z))<1
    print('sampled buck',k,'cross',cr,'max abs pole',max(abs(z)))
    return dict(crossings_Hz_phase_deg_PM_deg=cr,max_abs_pole=float(max(abs(z))),duty=float(d),peak_A=float(x1[0]),valley_A=float(x0[0])),ff,hh

def resp(A,B,C,D,ff):
    return np.array([(C@np.linalg.solve(2j*np.pi*f*np.eye(len(A))-A,B)+D).item() for f in ff])
def graph(ax1,ax2,ff,H,label,ls='-'):
    ax1.semilogx(ff,20*np.log10(abs(H)),ls,label=label)
    ax2.semilogx(ff,np.unwrap(np.angle(H))*180/np.pi,ls,label=label)

fig,ax=plt.subplots(2,3,figsize=(14,7),sharex='col')
f=np.geomspace(1,6500,1000)
fl=np.geomspace(1,50000,1500)
for ctr,row in zip([.5,1.25,6],out):
    x,u,y,idle=op(ctr); A,B,C,D=lin(x,u)
    ma=np.array([0,1,1]); aa,bb,cc,dd=close(A,B,C,D,ma)
    H=resp(aa,bb[:,[14]],-cc[[11],:],-dd[np.ix_([11],[14])],f)
    graph(ax[0,0],ax[1,0],f,H,f'CTR {ctr:g}')
    row['sampled_local_bucks']=[]
    for k in range(2):
        rs,ff,hs=sampled(k,x,u,y);row['sampled_local_bucks'].append(rs)
        if ctr==1.25:
            ix=[7+k,9+k,12+k,20+2*k,21+2*k]; j=k+1
            H=resp(A[np.ix_(ix,ix)],B[np.ix_(ix,[14+j])],-C[np.ix_([11+j],ix)],-D[np.ix_([11+j],[14+j])],fl)
            graph(ax[0,k+1],ax[1,k+1],fl,H,'Local averaged','--')
            mask=np.ones(3);mask[j]=0; aa,bb,cc,dd=close(A,B,C,D,mask)
            H=resp(aa,bb[:,[14+j]],-cc[[11+j],:],-dd[np.ix_([11+j],[14+j])],f)
            graph(ax[0,k+1],ax[1,k+1],f,H,'Coupled averaged')
            graph(ax[0,k+1],ax[1,k+1],ff,hs,'Local sampled',':')
for k,title in enumerate(['Flyback 5 V','Buck 3.3 V (nominal CTR)','Buck 15 V (nominal CTR)']):
    ax[0,k].set_title(title);ax[0,k].axhline(0,color='black',ls=':',lw=.8);ax[1,k].axhline(-180,color='black',ls=':',lw=.8)
    for a1 in ax[:,k]:a1.grid(True,which='both',alpha=.3)
    ax[0,k].set_ylabel('Gain (dB)');ax[1,k].set_ylabel('Phase (deg)');ax[1,k].set_xlabel('Frequency (Hz)');ax[0,k].legend(fontsize=9)
    if k:
        for a1 in ax[:,k]:a1.axvline(6500,color='gray',ls=':',lw=.8)
fig.suptitle('Try10 — independent numerical preview, not MATLAB/PLECS execution',fontsize=15)
fig.tight_layout();fig.savefig(Path(__file__).with_name('independent_bode_preview.png'),dpi=150);plt.close(fig)
Path(__file__).with_name('independent_validation.json').write_text(json.dumps(out,indent=2))
