function s=aux_buck_sampled(p,op,k)
% Local (AC-stiff input) sampled-data buck voltage-return ratio.
% Exact ON/OFF affine flow of the 5 states, CPL linearized around its DC
% voltage. COMP is checked at the real peak event; not a guessed PWM delay.
% No switching-waveform time stepping. Output of loop is COMP at turn-off,
% input is held injected comparator command, closed by q[k]=COMP_event[k].
% Includes the actual Islope ramp and the current sensor offset.
vi=op.y(1+4*(k-1)); vo=op.y(k+1); W=p.P(k+1); T=1/p.fsB;
G=1/(p.RfbTop(k)+p.RfbBot(k)); beta=p.RfbBot(k)*G;
e=eye(5); 
cv=(e(2,:)+p.ESRout(k)*(e(1,:)-e(3,:)))/(1+p.ESRout(k)*G);
[A1,g1]=affine(true,p,k,vi,vo,W,cv,G,beta,e);
[A2,g2]=affine(false,p,k,vi,vo,W,cv,G,beta,e);
x0=op.x([7+k,9+k,12+k,19+2*k,20+2*k]); x0=x0(:);
scale=max(abs(x0),.1); z=[x0./scale;op.duty(k+1)];
res=@(zz)periodic(zz,scale,T,A1,g1,A2,g2,p);
for it=1:45
    f=res(z);
    if norm(f,inf)<1e-10,break;end
    J=zeros(6);
    for j=1:6
        h=1e-5*max(abs(z(j)),.1); v=zeros(6,1);v(j)=h;
        J(:,j)=(res(z+v)-res(z-v))/(2*h);
    end
    assert(rcond(J)>1e-13,'Sampled buck periodic Jacobian singular.');
    step=-J\f; alpha=1; ok=false;
    while alpha>1e-9
        zn=z+alpha*step;
        if zn(6)>p.dminB && zn(6)<p.dmaxB && norm(res(zn))<norm(f)
            z=zn;ok=true;break;
        end
        alpha=alpha/2;
    end
    assert(ok,'Sampled buck periodic solution not found.');
end
[f,x0,x1,x2,F1,F2,d]=periodic(z,scale,T,A1,g1,A2,g2,p);
assert(norm(f,inf)<1e-8,'Sampled buck residual too large.');
f1=A1*x1+g1; f2=A2*x1+g2;
c=p.Ksense*e(1,:); den=c*f1+p.Islope/T;
assert(den>0 && den-e(5,:)*f1>0,'Degenerate peak current event.');
tx=-c*F1/den; tu=1/den;
B=F2*(f1-f2)*tu; A=F2*F1+(F2*(f1-f2))*tx;
C=e(5,:)*F1+(e(5,:)*f1)*tx; D=(e(5,:)*f1)*tu;
Acl=A+B*C/(1-D);
% Independent direct saltation check of the CLOSED comparator condition.
txCl=-(c-e(5,:))*F1/(den-e(5,:)*f1);
Acl2=F2*F1+(F2*(f1-f2))*txCl;
assert(norm(Acl-Acl2,inf)<1e-8*max(1,norm(Acl2,inf)), ...
    'Sampled-data closure mismatch.');
% State scaling for well-conditioned frequency response.
S=diag(scale);
s.loop=-ss(S\A*S,S\B,C*S,D,T);
s.poles=eig(Acl); s.stable=all(abs(s.poles)<1); s.duty=d;
s.peak=x1(1); s.valley=x0(1);s.x0=x0;s.x1=x1;s.residual=f;
% Check no unintended early peak crossing or compensation clamp over cycle.
vout=zeros(1,201); comp=vout; hevent=zeros(1,101);
t=linspace(0,d*T,101);
for j=1:numel(t)
    xx=flow(A1,g1,t(j),x0);vout(j)=cv*xx;comp(j)=xx(5);
    hevent(j)=p.Ksense*xx(1)+p.VsenseOffset+p.Islope*t(j)/T-xx(5);
end
t=linspace(0,(1-d)*T,101);
for j=2:numel(t)
    xx=flow(A2,g2,t(j),x1);vout(100+j)=cv*xx;comp(100+j)=xx(5);
end
assert(all(comp>0 & comp<p.VbClamp),'Sampled COMP crosses clamp.');
assert(all(hevent(1:end-1)<0),'Premature comparator trip in sampled model.');
s.rippleV=max(vout)-min(vout);
s.compRange=[min(comp),max(comp)];
end

function [A,g]=affine(on,p,k,vi,vo,W,cv,G,beta,e)
A=zeros(5);g=zeros(5,1); R=p.Rlo(k)+p.RLb(k);
if on,R=p.Rhi(k)+p.RLb(k);g(1)=vi/p.Lb(k);end
A(1,:)=(-cv-R*e(1,:))/p.Lb(k);
A(2,:)=(e(1,:)-e(3,:)-G*cv)/p.Cout(k);
% CPL: I(V) approx 2P/V0 - P/V0^2*V.
A(3,:)=(-W/vo^2*cv-e(3,:))/p.tauLoad; g(3)=2*W/vo/p.tauLoad;
A(4,:)=(e(5,:)-e(4,:))/(p.Rbz*p.Cbz);
A(5,:)=(-p.gm*beta*cv-(e(5,:)-e(4,:))/p.Rbz)/p.Cbp;
g(5)=p.gm*p.ref(k+1)/p.Cbp;
end

function [r,x0,x1,x2,F1,F2,d]=periodic(z,s,T,A1,g1,A2,g2,p)
x0=s.*z(1:5);d=z(6);
[x1,F1]=flow(A1,g1,d*T,x0);
[x2,F2]=flow(A2,g2,(1-d)*T,x1);
r=[(x2-x0)./s;p.Ksense*x1(1)+p.VsenseOffset+p.Islope*d-x1(5)];
end

function [y,F]=flow(A,g,t,x)
E=expm([A,g;zeros(1,6)]*t); F=E(1:5,1:5);y=F*x+E(1:5,6);
end
