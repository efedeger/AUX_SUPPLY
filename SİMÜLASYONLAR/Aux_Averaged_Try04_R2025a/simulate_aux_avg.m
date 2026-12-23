function data=simulate_aux_avg(p,kind,amount)
% Nonlinear averaged transient from DC equilibrium, not cold-start.
% amount fractional line/ref/load-current change. Load steps additive in A.
if nargin<1,p=aux_avg_params;end
if nargin<2,kind='load5';end
if nargin<3,amount=.01;end
op=aux_avg_operating_point(p);z0=op.x;w0=op.w;w1=w0;
switch lower(kind)
 case 'line',w1(1)=w0(1)*(1+amount);
 case 'reference',w1(2)=w0(2)*(1+amount);
 case 'load5',w1(3)=amount*op.y(13);
 case 'load20',w1(4)=amount*op.y(14);
 case 'loadaux',w1(5)=amount*op.y(15);
 otherwise,error('Unknown step kind.');
end
opts=odeset('RelTol',1e-7,'AbsTol',1e-9,'MaxStep',2e-5);
[t1,z1]=ode15s(@(~,x)checked(x,w0,p),[0 .01],z0,opts);
[t2,z2]=ode15s(@(~,x)checked(x,w1,p),[.01 .1],z1(end,:).',opts);
t=[t1;t2];z=[z1;z2];y=zeros(numel(t),numel(op.y));
for k=1:numel(t)
 w=w0;if k>numel(t1),w=w1;end
 [~,yy]=aux_avg_rhs(z(k,:).',w,p);y(k,:)=yy.';
end
figure('Color','w');tiledlayout(4,1);ttl={'5 V post CLC','20 V','Aux','COMP'};
for k=1:4,nexttile;j=k;if k==4,j=6;end;plot(t*1e3,y(:,j),'LineWidth',1.2);title(ttl{k});ylabel('V');grid on;end
xlabel('Time (ms)');data=struct('t',t,'z',z,'y',y,'kind',kind,'amount',amount);
end
function dx=checked(x,w,p)
[dx,~,q]=aux_avg_rhs(x,w,p);
if ~q.valid,error('Outside active unsaturated DCM region; use switching model for this test.');end
end
