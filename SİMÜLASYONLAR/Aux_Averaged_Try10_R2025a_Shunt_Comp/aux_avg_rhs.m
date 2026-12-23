function [dx,y,q]=aux_avg_rhs(x,w,cmd,p,dutyMode)
% All voltage loops opened at command inputs; feedback circuitry remains
% connected electrically. cmd=[CS command in V; buck1 COMP V; buck2 COMP V]
% dutyMode=true substitutes explicit [Dfly D3 D15] (inner current loops open).
% w=[Vin; refTL; ref3; ref15; CTR; P5;P3;P15;Paux; I5;I3;I15;Iaux;I21].
% x=[vC3_F;v5;vC8_F;v21;vC4_F;vAuxCap;iLf;iL3;iL15;
%    vCo3;vCo15;iCPL(4);vAmp;vC9;vC1;vCOMP_F;vC10;vCz3;vCOMP3;vCz15;vCOMP15].
% y=[V5;V3;V15;VAux;V21;Vpre; iL3;iL15; Dfly;D3;D15;
%    CSreturn;COMP3;COMP15; COMPfly; Ipk; Iin3;Iin15; ILED;IK; VfbTL].
x=x(:); w=w(:); cmd=cmd(:);
% In the old circuit x(17), the series branch capacitor, is absent.
% Expand only for indexing. x(18) now stores the only K-REF voltage.
if p.singleCap, x=[x(1:16);0;x(17:end)]; end
v5=x(2); v21=x(4); vi=[v5;v21]; il=x(8:9);
Gfb=1./(p.RfbTop+p.RfbBot); Gen=1./(p.RenTop+p.RenBot);
beta=p.RfbBot./(p.RfbTop+p.RfbBot);
% Load disturbance currents in A, added AFTER the native CPL filter.
iLoad=x(12:15)+w(10:13); 
vo=(x(10:11)+p.ESRout.*(il-iLoad(2:3)))./(1+p.ESRout.*Gfb);
icOut=il-iLoad(2:3)-Gfb.*vo;
% Explicit TL431/opto feedback states.
vk=p.VkaOffset+x(16); vr=vk-x(18);
iKR=vr*(1/p.R18+1/p.R19)-v5/p.R18;
if p.singleCap
    dv9=0; dvKR=iKR/p.Cold;  % no R1 or C1 branch
else
    iR=(x(18)-x(17))/p.R1;
    dv9=iR/p.C9; dvKR=(iKR-iR)/p.C1;
end
ibr=(v5-vk-p.Vled)/p.R20;
if ibr>=p.Vled/p.R21, iLed=ibr-p.Vled/p.R21;
else, ibr=(v5-vk)/(p.R20+p.R21); iLed=0; end
ik=ibr-iKR; iOpt=w(5)*min(x(19)/p.VceSat,1)*iLed;
iCompR=(x(19)-x(20))/p.R22;
ampTarget=p.Atl*(w(2)-vr);
df=[2*pi*p.ftl*(min(max(ampTarget,0),p.VtlMax)-x(16));
    dv9;dvKR;
    (p.Isource-iOpt-iCompR)/p.Cvce; iCompR/p.C10];
ifb=ibr+(v5-vr)/p.R18;
csRaw=p.compGain*(x(19)-p.VcompOffset);
csReturn=min(max(csRaw,0),p.VcsMax);
% Buck error amplifier, Type II and COMP high/low Zener.
% At the intended OP both EN relays are ON and soft-start has finished.
vcomp=x([22 24]); vz=x([21 23]); vcomp=vcomp(:); vz=vz(:);
ig=p.gm*(w(3:4)-beta.*vo);
iz=(vcomp-vz)/p.Rbz;
iclamp=max(vcomp-p.VbClamp,0)/(p.RbClamp+.01)+min(vcomp+.9,0)/(p.RbClamp+.01);
dcomp=(ig-iz-iclamp)/p.Cbp; dvz=iz/p.Cbz;
if dutyMode, db=cmd(2:3); else, db=aux_buck_duty(vi,vo,il,cmd(2:3),p); end
ib=db.*il;
% Averaged power stage; switching ripple and sampled-data effects excluded.
[Id,fq]=aux_flyback_cycle(x([1 4 6]),x(7),iLoad(4),w(1),cmd(1),p,dutyMode);
vpre=x(1)+p.ESRrect(1)*(Id(1)-x(7));
vaux=x(6)+p.ESRrect(3)*(Id(3)-iLoad(4));
ipost=(v5-x(3))/p.ESRpost;
i21cap=(v21-x(5))/p.ESRrect(2);
dil=(db.*vi-vo-(p.RLb+p.Rlo+(p.Rhi-p.Rlo).*db).*il)./p.Lb;
vcpl=[v5;vo;vaux];
iTarget=w(6:9).*max(vcpl,0)./max(vcpl,p.VminLoad).^2;
dx=[(Id(1)-x(7))/p.Crect(1);
    (x(7)-ipost-iLoad(1)-ib(1)-Gen(1)*v5-ifb)/p.Cin(1);
    ipost/p.Cpost;
    (Id(2)-i21cap-ib(2)-Gen(2)*v21-w(14))/p.Cin(2);
    i21cap/p.Crect(2);
    (Id(3)-iLoad(4))/p.Crect(3);
    (vpre-v5-p.RLf*x(7))/p.Lf;
    dil; icOut./p.Cout;
    (iTarget-x(12:15))/p.tauLoad;df;
    dvz(1);dcomp(1);dvz(2);dcomp(2)];
if p.singleCap, dx(17)=[]; end % 23 independent states; no dummy pole
y=[v5;vo;vaux;v21;vpre;il;fq.duty;db;csReturn;vcomp;x(19);fq.Ipk;ib;iLed;ik;vr];
q=fq; q.db=db; q.EN=vi.*p.RenBot./(p.RenTop+p.RenBot);
q.ampTarget=ampTarget; q.csRaw=csRaw; q.vcomp=vcomp;
q.iLed=iLed; q.ik=ik; q.vfb=vr; q.Iload=iLoad; q.iLf=x(7);
end
