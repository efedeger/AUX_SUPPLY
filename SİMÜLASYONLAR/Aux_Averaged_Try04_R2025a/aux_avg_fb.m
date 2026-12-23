function [df,b]=aux_avg_fb(f,v5,ref5,p)
% Active-region TL431/opto model. f=[vAmp;vC7;vCOMP;(vC5);(vC8)].
% Ref5 perturbation refers to output-equivalent TL431 setpoint, not VREF pin.
% The internal offset diode is ideal and assumed conducting.
vk=p.VkaOffset+f(1);
G=1/p.R14+1/p.R16;
if p.Rz==0
    vr=vk-f(2);
    iKR=G*vr-v5/p.R14;
    dc7=iKR/(p.C7+p.C5);
elseif p.C5==0
    vr=(vk-f(2)+p.Rz*v5/p.R14)/(1+p.Rz*G);
    iKR=G*vr-v5/p.R14;
    dc7=iKR/p.C7;
else
    vr=vk-f(4);
    iKR=G*vr-v5/p.R14;
    is=(f(4)-f(2))/p.Rz;
    dc7=is/p.C7;dc5=(iKR-is)/p.C5;
end
% LED with constant Vf and zero Ron, paralleled by R12.
ibr=(v5-vk-p.Vled)/p.R17;
if ibr>=p.Vled/p.R12
    iLED=ibr-p.Vled/p.R12;
else
    ibr=(v5-vk)/(p.R17+p.R12);iLED=0;
end
ik=ibr-iKR;
ic=p.CTR*min(f(3)/p.VceSat,1)*iLED;
ampTarget=p.Atl*(ref5/2-vr);
da=2*pi*p.ftl*(min(max(ampTarget,0),p.VtlMax)-f(1));
% COMP node: Cce directly to ground, Rcomp and C8 in series to ground.
% With Rcomp=0 the two capacitors are in parallel, exactly as in Try04.
if p.Rcomp==0
    dcomp=(p.Isource-ic)/(p.C8+p.Cvce);
else
    iRcomp=(f(3)-f(end))/p.Rcomp;
    dcomp=(p.Isource-ic-iRcomp)/p.Cvce;
    dc8=iRcomp/p.C8;
end
df=[da;dc7;dcomp];
if p.Rz>0&&p.C5>0,df=[df;dc5];end
if p.Rcomp>0,df=[df;dc8];end
raw=p.compGain*(f(3)-p.VcompOffset);
b=struct('Vka',vk,'Vfb',vr,'Iled',iLED,'Ik',ik,'Ic',ic, ...
 'Iin',ibr+(v5-vr)/p.R14,'Vcomp',f(3),'Vcs',min(max(raw,0),p.VcsMax), ...
 'rawVcs',raw,'ampTarget',ampTarget,'valid',ik>0&&iLED>0&&f(3)>p.VceSat&& ...
 ampTarget>0&&ampTarget<p.VtlMax&&raw>0&&raw<p.VcsMax);
end
