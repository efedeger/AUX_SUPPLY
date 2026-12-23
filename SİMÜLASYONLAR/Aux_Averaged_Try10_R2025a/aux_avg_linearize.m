function m=aux_avg_linearize(p,op)
% Linearize all feedback networks and power-stage equations at one OP.
% For voltage return ratios, cuts are at CS/COMP commands. Closure:
% u_cmd = y_return + delta_cmd; signs give L=-y_return/u_injected.
% This keeps both other regulators closed while measuring each return ratio.
if nargin<2, op=aux_avg_operating_point(p); end
u=[op.w;op.cmd]; nx=numel(op.x); nw=numel(op.w); ny=numel(op.y);
% State scaling reduces ill-conditioning from pF and uF time constants.
s=max(abs(op.x),.05);
[A,B,C,D]=fd(@(x,u)aux_avg_rhs(x,u(1:nw),u(nw+1:end),p,false),op.x,u,s);
[Adu,Bdu,Cdu,Ddu]=fd(@(x,u)aux_avg_rhs(x,u(1:nw),u(nw+1:end),p,true),op.x,[op.w;op.duty],s);
% In ideal unsaturated DCM with fixed peak command, charge per cycle
% is independent of Vin; only the on-time changes. Remove FD roundoff.
B(:,1)=0; D([1:8 10:21],1)=0;
ret=12:14; qin=nw+(1:3);
assert(norm(D(ret,qin),inf)<1e-9,'Unexpected direct command-to-command feedthrough.');
m.open=ss(A,B,C,D);
[m.closed,m.Ac]=close_loops(A,B,C,D,ret,nw,[1 1 1]);
m.allReturn=-m.open(ret,qin); % three-loop return matrix, all command cuts open
m.duty=ss(Adu,Bdu,Cdu,Ddu);
m.poles=eig(m.Ac);
m.stable=all(real(m.poles)<0);
for k=1:3
    mask=ones(1,3);mask(k)=0;
    [sys,Ak]=close_loops(A,B,C,D,ret,nw,mask);
    m.cut{k}=sys; m.loop{k}=-sys(ret(k),qin(k));
    m.cutPoles{k}=eig(Ak);
end
% Local buck analysis, upstream source AC-stiff. Keep actual DC bus,
% sense/compensation and CPL dynamics. State indices include ONLY that buck.
% Voltages at its input are held constant (not perturbing flyback).
for k=1:2
    idx=[7+k,9+k,ifelse(k==1,13,14),20+2*k-1,20+2*k];
    j=k+1;
    localA=A(idx,idx); localB=B(idx,qin(j)); localC=C(ret(j),idx); localD=D(ret(j),qin(j));
    m.localLoop{k}=-ss(localA,localB,localC,localD);
    m.localPoles{k}=eig(localA+localB*localC);
    m.localPlant{k}=ss(localA,localB,C(j,idx),D(j,qin(j)));
end
m.nw=nw; m.nx=nx; m.ny=ny; m.scale=s;
m.outputNames={'V5','V3p3','V15','VAux','V21','Vpre','IL3p3','IL15', ...
    'Dfly','D3p3','D15','CSreturn','COMP3p3','COMP15','COMPfly',...
    'IpkFly','Iin3p3','Iin15','ILED','IK','VfbTL'};
m.inputNames={'Vin','RefTL','Ref3p3','Ref15','CTR','P5','P3p3','P15','PAux',...
    'I5','I3p3','I15','IAux','I21','CmdFly','Cmd3p3','Cmd15'};
m.closed.InputName=m.inputNames; m.closed.OutputName=m.outputNames;
m.open.InputName=m.inputNames; m.open.OutputName=m.outputNames;
m.duty.InputName=[m.inputNames(1:nw),{'DutyFly','Duty3p3','Duty15'}];
m.duty.OutputName=m.outputNames;
end

function [sys,Ac]=close_loops(A,B,C,D,ret,nw,mask)
Q=diag(mask); Bq=B(:,nw+(1:3)); Dq=D(:,nw+(1:3));
F=Q*C(ret,:); H=Q*D(ret,:);
Ac=A+Bq*F; Bc=B+Bq*H;
Cc=C+Dq*F; Dc=D+Dq*H;
sys=ss(Ac,Bc,Cc,Dc);
end

function [A,B,C,D]=fd(fun,x,u,s)
% x perturbations in physical coordinates; matrices in scaled coordinates.
[~,y]=fun(x,u);
n=numel(x); m=numel(u); r=numel(y);
A=zeros(n); B=zeros(n,m); C=zeros(r,n); D=zeros(r,m);
for k=1:n
    h=1e-5*s(k); e=zeros(n,1); e(k)=h;
    [fp,yp]=fun(x+e,u); [fm,ym]=fun(x-e,u);
    A(:,k)=((fp-fm)/(2*h))./s*s(k);
    C(:,k)=(yp-ym)/(2*h)*s(k);
end
for k=1:m
    h=1e-5*max(abs(u(k)),.01); e=zeros(m,1); e(k)=h;
    [fp,yp]=fun(x,u+e); [fm,ym]=fun(x,u-e);
    B(:,k)=((fp-fm)/(2*h))./s;
    D(:,k)=(yp-ym)/(2*h);
end
end

function x=ifelse(c,a,b)
if c,x=a;else,x=b;end
end
