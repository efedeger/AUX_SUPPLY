function op=aux_avg_operating_point(p)
% DC solve with active TL431/LED and unsaturated peak current comparator.
aux_avg_validate(p);
beta=p.R16/(p.R14+p.R16);
iLED=p.Isource/p.CTR;
ibr=iLED+p.Vled/p.R12;
% At DC, compensation capacitor carries no current; divider gives vfb=beta*V5.
v5=(p.Atl*p.Vref/2+p.VkaOffset+p.Vled+p.R17*ibr)/(1+p.Atl*beta);
va=v5-p.VkaOffset-p.Vled-p.R17*ibr;vk=p.VkaOffset+va;
vc7=vk-beta*v5;
w=[p.Vin;p.Vref;zeros(3,1)];
z=[21;16.5;.81]./[20;16;1];scale=[20;16;1];
% Use a separate local function, not a nested function. MATLAB nested
% workspaces can share variables and corrupt finite-difference perturbations.
res=@(zz)dc_residual(zz,scale,p,v5,va,vc7,ibr,w);
for it=1:100
    f=res(z);
    if norm(f,inf)<1e-10,break;end
    J=zeros(3);
    for j=1:3
        h=1e-5*max(abs(z(j)),.1);
        delta=zeros(3,1);delta(j)=h;
        fPlus=res(z+delta);
        fMinus=res(z-delta);
        J(:,j)=(fPlus-fMinus)/(2*h);
    end
    if rcond(J)<1e-13,error('DC Jacobian singular; check power/turns/limits.');end
    d=-J\f;alpha=1;accepted=false;
    while alpha>1e-8
        zn=z+alpha*d;
        if all(zn>0)
            try
                if norm(res(zn))<norm(f),z=zn;accepted=true;break;end
            catch
            end
        end
        alpha=alpha/2;
    end
    if ~accepted,error('No DC solution in active DCM region.');end
end
[f,state,y,q,dx]=dc_residual(z,scale,p,v5,va,vc7,ibr,w);
assert(norm(f,inf)<1e-8&&norm(dx,inf)<1e-3,'DC root did not converge.');
assert(q.valid,'DC point outside active TL431/LED or unsaturated DCM region.');
op=struct('x',state,'w',w,'u',[y(5);w],'y',y,'q',q,'residual',dx,'iterations',it);
end

function [r,x,y,q,dx]=dc_residual(zz,scale,p,v5,va,vc7,ibr,w)
        physical=zz.*scale; vv=[v5;physical(1:2)];
        ics=p.Pcpl(:).*max(vv,0)./max(vv,p.Vmin(:)).^2;
        iload=ics+p.Gload(:).*vv+p.Iload(:);
        ifb=ibr+v5/(p.R14+p.R16); i5=iload(1)+ifb;
        comp=p.VcompOffset+physical(3)/p.compGain;
        x=[v5+p.RLf*i5;vv(2:3);v5;i5;ics;va;vc7;comp];
        if p.Rz>0&&p.C5>0,x=[x;vc7];end
        % At DC there is no current through Rcomp-C8; vC8 = vCOMP.
        if p.Rcomp>0,x=[x;comp];end
        [dx,y,q]=aux_avg_rhs(x,w,p,physical(3));
        r=(q.IsecMean-iload-[ifb;0;0])./max(iload+[ifb;0;0],.01);
end
