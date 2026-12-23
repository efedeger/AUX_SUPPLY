function checks=test_aux_avg(p)
if nargin<1||isempty(p),p=aux_avg_params;end
op=aux_avg_operating_point(p);m=aux_avg_linearize(p,op);
m2=aux_avg_linearize(p,op,2e-5);
d1=[m.A m.B;m.C m.D];d2=[m2.A m2.B;m2.C m2.D];
je=norm(d1-d2,'fro')/max(1,norm(d1,'fro'));
assert(je<1e-3,'Jacobian sensitive to step.');
% Independently verify feedback closure via frequency-domain return ratio.
f=logspace(0,log10(p.fs/10),250);err=0;scale=1;
for k=1:numel(f)
    w=2*pi*f(k);
    H=freqresp(m.P,w);H=H(:,:,1);Hc=freqresp(m.Pcl,w);Hc=Hc(:,:,1);
    expected=H(:,2:end)+H(:,1)*H(5,2:end)/(1-H(5,1));
    err=max(err,max(abs(expected(:)-Hc(:))));scale=max(scale,max(abs(Hc(:))));
end
assert(err/scale<1e-3,'Loop closure and direct closed Jacobian disagree.');
assert(norm(op.residual,inf)<1e-3);
checks=struct('maxDCResidual',norm(op.residual,inf),'JacobianError',je, ...
 'closureError',err/scale,'idleFraction',op.q.idleDuty,'stable',m.stable);
disp(checks)
end
