"""Independent numerical check of Try04 averaged model using NumPy/SciPy.
Not MATLAB or PLECS execution. Diode charge uses Gaussian quadrature and
active-set inversion rather than MATLAB's analytical integral.
"""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import root,brentq
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigvals
a=np.array([5,19,15])/97
Lm=3.265e-3; fs=65000.; T=1/fs; R=5.661; Rs=3.
C=np.array([.001,.0001,.000047,.0001]); e=np.array([.013,.074,.35,.018])
rw=np.array([.0076,.13,.41])+.001; Lf=4.7e-6
pn=np.array([4.22,2.22,.316]);vm=np.array([4,16,10]);tl=1e-5
rt=rb=2500.;rl=120.;rled=1000.;beta=.5
A=750.;wt=2*np.pi*2500;led=1.2;vs=.3;isrc=.001;cvce=1e-11
nodes,weights=leggauss(20)
def cpl(v,P):return P*np.maximum(v,0)/np.maximum(v,vm)**2
def charge(x,cmd,vin,ic,G,method='quad'):
    ton=min(-Lm/R*np.log1p(-np.clip(cmd,0,1)/Rs*R/vin),.48*T)
    ip=vin/R*(-np.expm1(-R*ton/Lm))
    k=1/(1+e[1:3]*G[1:]);rs=rw+np.r_[e[0],e[1:3]*k]
    h=(np.r_[x[0]-e[0]*x[4],k*(x[1:3]-e[1:3]*ic[1:])]+.7)/a
    g=a*a/rs;ix=np.argsort(h);hs=h[ix];gs=g[ix]
    q=np.zeros(3); td=0
    if method=='quad':
        cuts=[0]+[m for hj in hs[1:] if 0<(m:=sum(g*np.maximum(hj-h,0)))<ip]+[ip]
        for lo,hi in zip(cuts[:-1],cuts[1:]):
            mid=(lo+hi)/2;half=(hi-lo)/2;m=mid+half*nodes
            # invert current-to-reflected-voltage using active set observed at interval midpoint
            active=h<=np.min(h)+1e-12
            for _ in range(3):
                v=(mid+np.dot(g[active],h[active]))/sum(g[active])
                nxt=v>=h-1e-12
                if np.array_equal(nxt,active):break
                active=nxt
            vr=(m+np.dot(g[active],h[active]))/sum(g[active])
            ii=np.maximum((vr[:,None]-h[None,:])*a/rs,0)
            q+=Lm*half*np.sum(weights[:,None]*ii/vr[:,None],axis=0)
            td+=Lm*half*np.sum(weights/vr)
    else:
        for j in range(1,4):
            ac=ix[:j]; gg=sum(g[ac]); hh=np.dot(g[ac],h[ac])
            lo=sum(g[ac]*(hs[j-1]-h[ac]))
            hi=min(ip,sum(g[ac]*(hs[j]-h[ac]))) if j<3 else ip
            if hi<=lo:continue
            vl=(lo+hh)/gg;dv=(hi-lo)/gg;r=dv/vl;ell=np.log1p(r)
            rem=vl*(r*r/2-r**3/3+r**4/4-r**5/5) if abs(r)<1e-4 else dv-vl*ell
            q[ac]+=Lm*gg*a[ac]/rs[ac]*(rem+(vl-h[ac])*ell)
            td+=Lm*gg*ell
    return q/T,np.array([ip,ton/T,td/T,1-(ton+td)/T])
def fb(f,v,ref,C7,C8,Rz,C5,ctr,Rcomp=0.):
    va,vc,comp=f[:3];vk=va+2.5;g=1/rt+1/rb
    if Rz==0:
        vr=vk-vc; ir=g*vr-v/rt;dvc=ir/(C7+C5)
    elif C5==0:
        vr=(vk-vc+Rz*v/rt)/(1+Rz*g);ir=g*vr-v/rt;dvc=ir/C7
    else:
        vr=vk-f[3];ir=g*vr-v/rt;isr=(f[3]-vc)/Rz;dvc=isr/C7;dvp=(ir-isr)/C5
    br=(v-vk-led)/rl
    if br>=led/rled: il=br-led/rled
    else: br=(v-vk)/(rl+rled);il=0.
    ik=br-ir;ic=ctr*min(comp/vs,1)*il
    da=wt*(np.clip(A*(ref/2-vr),0,5)-va)
    if Rcomp==0:
        d=np.r_[da,dvc,(isrc-ic)/(C8+cvce)]
    else:
        irc=(comp-f[-1])/Rcomp
        d=np.r_[da,dvc,(isrc-ic-irc)/cvce]
    if Rz>0 and C5>0:d=np.r_[d,dvp]
    if Rcomp>0:d=np.r_[d,irc/C8]
    return d,np.array([np.clip((comp-1.4)/3,0,1),comp,il,ik,ic,br+(v-vr)/rt])
def rhs(z,w,cmd=None,*,P=pn,G=np.zeros(3),I=np.zeros(3),C7=1e-5,C8=1e-6,Rz=0.,C5=0.,ctr=1.25,Rcomp=0.,method='quad'):
    x=z[:5];f=z[8:];ic=z[5:8]+I+w[2:];vk=f[0]+2.5;g=1/rt+1/rb
    if Rz==0: aa=vk-f[1];bb=0.
    elif C5==0: aa=(vk-f[1])/(1+Rz*g);bb=(Rz/rt)/(1+Rz*g)
    else: aa=vk-f[3];bb=0.
    # independent scalar KCL zero of v+ESR*(iLoad-iLf)-vC4
    def kcl(v):
        _,b=fb(f,v,w[1],C7,C8,Rz,C5,ctr,Rcomp)
        return v+e[3]*(ic[0]+G[0]*v+b[-1]-x[4])-x[3]
    v=brentq(kcl,x[3]-10,x[3]+10,xtol=1e-13)
    df,b=fb(f,v,w[1],C7,C8,Rz,C5,ctr,Rcomp)
    if cmd is None:cmd=b[0]
    id,diag=charge(x,cmd,w[0],ic,G,method)
    vpre=x[0]+e[0]*(id[0]-x[4])
    v23=(x[1:3]+e[1:3]*(id[1:]-ic[1:]))/(1+e[1:3]*G[1:])
    vv=np.r_[v,v23]
    dx=np.r_[(id[0]-x[4])/C[0],(id[1:]-ic[1:]-G[1:]*v23)/C[1:3],
             (x[4]-ic[0]-G[0]*v-b[-1])/C[3],(vpre-v)/Lf]
    return np.r_[dx,(cpl(vv,P)-z[5:8])/tl,df],np.r_[vv,vpre,b[:5],diag[[0,1,3]],ic+G*vv],diag,id
def op(**kw):
    ctr=kw.get('ctr',1.25);P=kw.get('P',pn);G=kw.get('G',np.zeros(3));I=kw.get('I',np.zeros(3))
    br=isrc/ctr+led/rled;v5=(A*2.5+2.5+led+rl*br)/(1+A*beta)
    va=v5-2.5-led-rl*br;vc=va+2.5-beta*v5;fbcur=br+v5/(rt+rb)
    w=np.array([325.,5.,0.,0.,0.])
    def res(q,full=False):
        vv=np.r_[v5,q[:2]];curr=cpl(vv,P);it=curr+G*vv+I+np.r_[fbcur,0,0]
        z=np.r_[v5,vv[1:],v5,it[0],curr,va,vc,1.4+3*q[2]]
        if kw.get('Rz',0)>0 and kw.get('C5',0)>0:z=np.r_[z,vc]
        if kw.get('Rcomp',0)>0:z=np.r_[z,1.4+3*q[2]]
        d,y,diag,id=rhs(z,w,q[2],**kw)
        return (z,w,d,y,diag,id) if full else (id-it)/np.maximum(it,.01)
    so=root(res,[21,16.5,.81],tol=1e-10);assert so.success,so
    return res(so.x,True)
def jac(fun,x,rel=1e-5):
    x=np.array(x);y=fun(x);J=np.zeros((len(y),len(x)))
    for i in range(len(x)):
        h=rel*max(abs(x[i]),.01);d=np.zeros_like(x);d[i]=h
        J[:,i]=(fun(x+d)-fun(x-d))/(2*h)
    return J
def lin(z,w,y,**kw):
    u=np.r_[y[4],w]
    def f(x,u):return np.concatenate(rhs(x,u[1:],u[0],**kw)[:2])
    def g(x,w):return np.concatenate(rhs(x,w,**kw)[:2])
    n=len(z);j=jac(lambda x:f(x,u),z);k=jac(lambda u:f(z,u),u)
    jc=jac(lambda x:g(x,w),z);kc=jac(lambda w:g(z,w),w)
    return (j[:n],k[:n],j[n:],k[n:]),(jc[:n],kc[:n],jc[n:],kc[n:])
def freq(sys,f):
    a,b,c,d=sys;return c@np.linalg.solve(2j*np.pi*f*np.eye(len(a))-a,b)+d
def check_case(**kw):
    z,w,d,y,diag,id=op(**kw)
    assert max(abs(d))<1e-3 and diag[3]>0 and 0<y[4]<1
    oo,cc=lin(z,w,y,**kw);poles=eigvals(cc[0])
    L=lambda f:-freq(oo,f)[4,0]
    f=np.geomspace(.1,65000,2000);ll=np.array([L(v) for v in f])
    ph=np.unwrap(np.angle(ll))*180/np.pi
    # unwrap low-frequency loop phase to negative branch
    if ph[0]>0:ph-=360
    crossover=[];gm=[]
    for j in range(len(f)-1):
        if (abs(ll[j])-1)*(abs(ll[j+1])-1)<0:
            fc=brentq(lambda q:abs(L(q))-1,f[j],f[j+1])
            angle=np.angle(L(fc),deg=True)
            pm=(180+angle+180)%360-180
            crossover.append([fc,float(pm)])
        if ll[j].imag*ll[j+1].imag<0:
            fc=brentq(lambda q:L(q).imag,f[j],f[j+1])
            if L(fc).real<0:gm.append([fc,float(-20*np.log10(abs(L(fc))))])
    err=0;scale=1
    for v in np.geomspace(1,6500,100):
        h=freq(oo,v);hc=freq(cc,v)
        exp=h[:,1:]+h[:,[0]]@h[[4],1:]/(1-h[4,0])
        err=max(err,max(abs(exp-hc).ravel()));scale=max(scale,max(abs(hc).ravel()))
    assert err/scale<1e-3,(err,scale)
    # independent Gaussian quadrature vs MATLAB-style analytic charge
    maxq=0
    for seed in range(10):
        rng=np.random.default_rng(seed);xx=z[:5]*(1+rng.uniform(-.003,.003,5))
        G=kw.get('G',np.zeros(3));I=kw.get('I',np.zeros(3))
        ia=z[5:8]+I;cmd=y[4]*(1+rng.uniform(-.01,.01))
        q1,_=charge(xx,cmd,w[0],ia,G);q2,_=charge(xx,cmd,w[0],ia,G,'analytic')
        maxq=max(maxq,max(abs(q1-q2)))
    assert maxq<1e-8
    info=dict(V5_V=y[0],V20_V=y[1],Vaux_V=y[2],Vcs_V=y[4],Vcomp_V=y[5],Iled_A=y[6],Ik_A=y[7],Ic_A=y[8],Ipk_A=diag[0],duty=diag[1],demag=diag[2],idle=diag[3],max_rhs_residual=max(abs(d)),open_RHP_poles=int(sum(eigvals(oo[0]).real>1e-7)),stable=bool(max(poles.real)<0),poles=[[float(q.real),float(q.imag)] for q in poles],gain_crossovers_fc_PM=crossover,phase_crossovers_fc_GMdB=gm,closure_relative_error=err/scale,charge_error_A=float(maxq))
    return info,oo,cc,z,w,y
if __name__=='__main__':
    report={}
    for name,opts in [('Try04',{}),('C8_10u',{'C8':10e-6}),('C8_1n',{'C8':1e-9}),('resistive',{'P':np.zeros(3),'G':1/np.array([5.92,180,790])}),('TypeII_example',{'Rz':1000.,'C7':1e-6,'C5':1e-9}),('COMP_RC_220_10u',{'Rcomp':220.,'C8':10e-6}),('COMP_RC_680_1u',{'Rcomp':680.,'C8':1e-6}),('both_RC',{'Rcomp':220.,'C8':10e-6,'Rz':220.,'C5':10e-9})]:
        try:
            info,oo,cc,z,w,y=check_case(**opts);report[name]=info
            print(name,info['V5_V'],info['V20_V'],info['Vaux_V'],info['Ipk_A'],info['stable'],info['gain_crossovers_fc_PM'],info['phase_crossovers_fc_GMdB'],flush=True)
            if name=='Try04':
                import matplotlib
                matplotlib.use('Agg')
                import matplotlib.pyplot as plt
                ff=np.geomspace(1,6500,1200);ll=np.array([-freq(oo,i)[4,0] for i in ff]);ph=np.unwrap(np.angle(ll))*180/np.pi
                if ph[0]>0:ph-=360
                fig,ax=plt.subplots(2,1,sharex=True,figsize=(9,6))
                ax[0].semilogx(ff,20*np.log10(abs(ll)),color='#1565c0');ax[1].semilogx(ff,ph,color='#1565c0')
                ax[0].axhline(0,ls='--',color='gray');ax[1].axhline(-180,ls='--',color='gray');
                if ph.max()>100:ax[1].axhline(180,ls='--',color='gray')
                ax[0].set_ylabel('Magnitude (dB)');ax[1].set_ylabel('Phase (deg)');ax[1].set_xlabel('Frequency (Hz)')
                ax[0].set_title('Try04 - averaged voltage-loop return ratio (independent Python check)')
                for x in ax:x.grid(True,which='both',alpha=.3)
                fig.tight_layout();fig.savefig('nominal_loop_preview.png',dpi=160);plt.close(fig)
        except Exception as ex:
            print(name,'ERROR',repr(ex),flush=True);report[name]={'error':str(ex)}
    Path('independent_validation.json').write_text(json.dumps(report,indent=2))
    assert 'error' not in report['Try04']
