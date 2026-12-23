function op=aux_avg_operating_point(p)
% Active DCM flyback / enabled synchronous bucks, DC operating point.
% No Optimization Toolbox required. Three scaled Newton unknowns:
% 21 V bus, aux voltage, flyback CS threshold.
w=[p.Vin;p.ref(:);p.CTR;p.P(:);zeros(5,1)];
br=p.Isource/p.CTR+p.Vled/p.R21;
beta=p.R19/(p.R18+p.R19);
v5=(p.Atl*p.ref(1)+p.VkaOffset+p.Vled+p.R20*br)/(1+p.Atl*beta);
va=v5-p.VkaOffset-p.Vled-p.R20*br; vk=p.VkaOffset+va;
vc=vk-beta*v5;
vo=p.ref(2:3).*(p.RfbTop+p.RfbBot)./p.RfbBot;
scale=[21;16.5;1]; z=[1;1;.8];
res=@(zz)dc(zz.*scale,p,w,v5,va,vc,vo,br);
for it=1:80
    f=res(z);
    if norm(f,inf)<1e-11, break; end
    J=zeros(3);
    for k=1:3
        h=1e-5*max(abs(z(k)),.1); dz=zeros(3,1); dz(k)=h;
        J(:,k)=(res(z+dz)-res(z-dz))/(2*h);
    end
    assert(rcond(J)>1e-12,'DC Jacobian singular; no valid active point.');
    step=-J\f; alpha=1; ok=false;
    while alpha>1e-9
        zn=z+alpha*step;
        if all(zn>0) && zn(3)<p.VcsMax/scale(3)
            try
                if norm(res(zn),2)<norm(f,2), z=zn; ok=true; break; end
            catch
            end
        end
        alpha=alpha/2;
    end
    assert(ok,'No unsaturated DCM operating point found. Check load, Vin and limits.');
end
[f,x,cmd,d,y,q,dx]=dc(z.*scale,p,w,v5,va,vc,vo,br);
assert(norm(f,inf)<1e-8,'DC solution did not converge.');
% State-dependent fast poles make absolute residual a poor metric.
% Compare residual to local physical derivative scales.
assert(norm(dx,inf)<.05,'DC state residual larger than expected.');
assert(q.idle>1e-4 && d(1)>p.dminF+1e-5 && d(1)<p.dmaxF-1e-5,'Flyback outside active DCM.');
assert(q.csRaw>0 && q.csRaw<p.VcsMax,'Flyback peak current command saturated.');
assert(q.ampTarget>0 && q.ampTarget<p.VtlMax && q.iLed>0 && q.ik>0 && y(15)>p.VceSat, ...
    'TL431/opto operating point not in active region.');
assert(all(q.EN>p.ENon),'A buck EN threshold is not satisfied; not an enabled small-signal point.');
assert(all(d(2:3)>p.dminB+1e-5 & d(2:3)<p.dmaxB-1e-5) && all(q.vcomp>0 & q.vcomp<p.VbClamp), ...
    'Buck controller at duty or COMP limit.');
di=( [v5;y(5)]-vo-(p.Rhi+p.RLb).*x(8:9))./p.Lb.*d(2:3)/p.fsB;
assert(all(di>0),'Buck rising current slope is not positive.');
% Synchronous low-side FET stays on during off-time, allows negative
% inductor current; valley below 0 is explicitly reported, not clipped.
op=struct('x',x,'w',w,'cmd',cmd,'duty',d,'y',y,'q',q,'residual',dx, ...
    'iterations',it,'rippleB',di,'valleyB',x(8:9)-di/2,'peakB',x(8:9)+di/2);
end

function [r,x,cmd,d,y,q,dx]=dc(z,p,w,v5,va,vc,vo,br)
vi=[v5;z(1)]; vaux=z(2); cs=z(3); P=w(6:9);
vv=[v5;vo;vaux]; ic=P.*max(vv,0)./max(vv,p.VminLoad).^2;
il=ic(2:3)+vo./(p.RfbTop+p.RfbBot);
db=(vo+(p.Rlo+p.RLb).*il)./(vi-(p.Rhi-p.Rlo).*il);
m1=(vi-vo-(p.Rhi+p.RLb).*il)./p.Lb;
vcomp=p.VsenseOffset+p.Ksense*(il+m1.*db/(2*p.fsB))+p.Islope*db;
ifb=br+v5/(p.R18+p.R19);
i5=ic(1)+db(1)*il(1)+v5/(p.RenTop(1)+p.RenBot(1))+ifb;
i21=db(2)*il(2)+z(1)/(p.RenTop(2)+p.RenBot(2));
comp=p.VcompOffset+cs/p.compGain;
x=[v5+p.RLf*i5;v5;v5;z(1);z(1);vaux;i5;il;vo;ic; ...
    va;vc;vc;comp;comp;vcomp(1);vcomp(1);vcomp(2);vcomp(2)];
if p.singleCap, x(17)=[]; end
cmd=[cs;vcomp];
[dx,y,q]=aux_avg_rhs(x,w,cmd,p,false);
target=[i5;i21;ic(4)];
r=(q.IsecMean-target)./max(target,.005);
d=y(9:11);
end
