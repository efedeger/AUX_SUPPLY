function [Id,q]=aux_flyback_cycle(vbase,iLf,iAux,vin,cmd,p,dutyMode)
% Frozen-state DCM integration; secondary current sharing not fixed ratios.
% vbase=[rectifier 5V capacitor internal voltage; 21V rail; aux capacitor].
% 5V/aux ESR is instantaneous in diode conduction; 21V ideal Cin is
% directly across the rail, so its existing ESR branch is a slow state.
R=p.Rpri+p.Rsense+p.Rmos;
T=1/p.fsF;
if dutyMode
    d=cmd;
else
    cs=min(max(cmd,0),p.VcsMax);
    ip=cs/p.Rsense;
    d=-p.Lm/R*log1p(-min(ip*R/vin,1-1e-12))/T;
end
d=min(max(d,p.dminF),p.dmaxF); ton=d*T;
ip=vin/R*(-expm1(-R*ton/p.Lm));
a=p.Ns(:)/p.Np;
r=p.Rsec(:)+p.Rd+[p.ESRrect(1);0;p.ESRrect(3)];
h=(vbase(:)+p.Vf-[p.ESRrect(1)*iLf;0;p.ESRrect(3)*iAux])./a;
assert(all(h>0),'DCM model needs positive reflected output voltages.');
g=a.^2./r;
[hs,ix]=sort(h); gs=g(ix); Q=zeros(3,1); td=0;
for j=1:3
    ac=ix(1:j); G=sum(gs(1:j)); H=sum(gs(1:j).*hs(1:j));
    lo=sum(gs(1:j).*(hs(j)-hs(1:j)));
    if j<3, hi=min(ip,sum(gs(1:j).*(hs(j+1)-hs(1:j)))); else, hi=ip; end
    if hi<=lo, continue; end
    vl=(lo+H)/G; dv=(hi-lo)/G; k=dv/vl; ell=log1p(k);
    if k<1e-4, rem=vl*(k^2/2-k^3/3+k^4/4-k^5/5);
    else, rem=dv-vl*ell; end
    Q(ac)=Q(ac)+p.Lm*G*(a(ac)./r(ac)).*(rem+(vl-h(ac))*ell);
    td=td+p.Lm*G*ell;
end
Id=Q/T; z=R*ton/p.Lm;
if z<1e-3, Qin=vin/p.Lm*ton^2*(.5-z/6+z^2/24-z^3/120);
else, Qin=(vin*ton-p.Lm*ip)/R; end
q=struct('Ipk',ip,'duty',d,'demag',td/T,'idle',1-d-td/T, ...
   'Pin',vin*Qin/T,'IsecMean',Id);
end
