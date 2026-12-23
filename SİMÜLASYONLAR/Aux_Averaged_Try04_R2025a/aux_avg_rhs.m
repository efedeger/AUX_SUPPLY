function [dz,y,q]=aux_avg_rhs(z,w,p,openCmd)
% z=[vC1;vC2;vC3;vC4;iLf;iCPL5;iCPL20;iCPLaux;vAmp;vC7;vCOMP;(vC5);(vC8)].
% w=[Vin;output-equivalent ref;dI5;dI20;dIaux]. dI direct load perturbation (A).
% If openCmd supplied, break voltage loop at current-command input. Otherwise closed.
z=z(:);w=w(:);f=z(9:end); cur=z(6:8)+p.Iload(:)+w(3:5);
v5=aux_avg_v5(z(1:8),f,w(3),p);
[df,b]=aux_avg_fb(f,v5,w(2),p);
cmd=b.Vcs;if nargin>=4,cmd=openCmd;end
[dx,yp,q]=aux_avg_power(z(1:5),cmd,w(1),cur,v5,b.Iin,p);
vv=yp(1:3);
iTarget=p.Pcpl(:).*max(vv,0)./max(vv,p.Vmin(:)).^2;
di=(iTarget-z(6:8))./p.tauLoad(:);
dz=[dx;di;df];
% Returned sense command is exposed even with broken external loop.
y=[yp;b.Vcs;b.Vcomp;b.Iled;b.Ik;b.Ic;q.Ipk;q.duty;q.idleDuty;cur+p.Gload(:).*vv];
q.fb=b;q.valid=q.dcm&&~q.clamped&&b.valid;
end
