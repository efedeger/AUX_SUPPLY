function [dx,y,q] = aux_avg_power(x,VcsCmd,Vin,Iconst,v5,Ifeedback,p)
% Frozen-state cycle integrals for the original multi-winding DCM stage.
% x five power states; Iconst includes CPL filtered current, CCL and disturbance.
x=x(:);a=p.Ns(:)/p.Np;Gload=p.Gload(:);
R=p.Rpri+p.Rsense+p.Rmos; T=1/p.fs;
Vcs=min(max(VcsCmd,0),p.VcsMax); Imax=Vcs/p.Rsense;
% No slope compensation, as in source PLECS.
if R>0
    imaxDuty=Vin/R*(-expm1(-R*p.dmax*T/p.Lm));
    if Imax>=imaxDuty, tCmd=p.dmax*T;
    else,tCmd=-p.Lm/R*log1p(-Imax*R/Vin);end
else
    tCmd=p.Lm*Imax/Vin;
end
ton=min(max(tCmd,p.dmin*T),p.dmax*T);
if R>0
    Ipk=Vin/R*(-expm1(-R*ton/p.Lm));
    z=R*ton/p.Lm;
    if abs(z)<1e-3
        Qin=Vin/p.Lm*ton^2*(.5-z/6+z^2/24-z^3/120);
    else
        Qin=(Vin*ton-p.Lm*Ipk)/R;
    end
else
    Ipk=Vin*ton/p.Lm;Qin=.5*Ipk*ton;
end
k=1./(1+p.ESR(2:3).*Gload(2:3));
r=p.Rsec(:)+p.Rd(:)+[p.ESR(1); p.ESR(2:3).*k];
E=[x(1)-p.ESR(1)*x(5);k.*(x(2:3)-p.ESR(2:3).*Iconst(2:3))]+p.Vf(:);
h=E./a; g=a.^2./r;
assert(all(h>0),'DCM frozen-state model requires positive reflected diode thresholds (not a cold-start model).');
% Simultaneous conducting winding set, exact integration over magnetizing current.
[hs,ix]=sort(h); gs=g(ix); Q=zeros(3,1); td=0;
for j=1:3
    active=ix(1:j); G=sum(gs(1:j)); H=sum(gs(1:j).*hs(1:j));
    mlo=sum(gs(1:j).*(hs(j)-hs(1:j)));
    if j<3, mhi=sum(gs(1:j).*(hs(j+1)-hs(1:j)));else,mhi=Ipk;end
    mhi=min(mhi,Ipk);
    if mhi<=mlo,continue;end
    vl=(mlo+H)/G; dv=(mhi-mlo)/G;
    ratio=dv/vl; ell=log1p(ratio);
    % Numerically stable integral of 1-h/v over interval.
    if abs(ratio)<1e-4
        rem=vl*(ratio^2/2-ratio^3/3+ratio^4/4-ratio^5/5);
    else,rem=dv-vl*ell;end
    td=td+p.Lm*G*ell;
    Q(active)=Q(active)+p.Lm*G*(a(active)./r(active)).*(rem+(vl-h(active))*ell);
end
Id=Q/T;
v1=x(1)+p.ESR(1)*(Id(1)-x(5));
v23=k.*(x(2:3)+p.ESR(2:3).*(Id(2:3)-Iconst(2:3)));
dx=[(Id(1)-x(5))/p.C(1); ...
    (Id(2:3)-Iconst(2:3)-Gload(2:3).*v23)./p.C(2:3); ...
    (x(5)-Iconst(1)-Gload(1)*v5-Ifeedback)/p.C(4); ...
    (v1-v5-p.RLf*x(5))/p.Lf];
y=[v5;v23;v1];
q=struct('Ipk',Ipk,'IsecMean',Id,'duty',ton/T,'demagDuty',td/T, ...
    'idleDuty',1-(ton+td)/T,'Pin',Vin*Qin/T,'Pstored',.5*p.Lm*Ipk^2/T, ...
    'Pload',sum((Gload.*y(1:3)+Iconst).*y(1:3)),'Vcs',Vcs,'dcm',ton+td<T, ...
    'clamped',tCmd<=p.dmin*T||tCmd>=p.dmax*T||VcsCmd<=0||VcsCmd>=p.VcsMax);
end
