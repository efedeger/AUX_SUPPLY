function m=aux_avg_linearize(p,op,rel)
% Exact interconnection: linearize open and closed nonlinear equations.
% Open loop cut is at the CS command (not at secondary sense node).
if nargin<2||isempty(op),op=aux_avg_operating_point(p);end
if nargin<3,rel=1e-5;end
z=op.x;w=op.w;
[A,B,C,D]=jac(@(x,u)aux_avg_rhs(x,u(2:end),p,u(1)),z,op.u);
[Ac,Bc,Cc,Dc]=jac(@(x,u)aux_avg_rhs(x,u,p),z,w);
[Af,Bf,Cf,Df]=jac(@fb,z(9:end),[op.y(1);w(2)]);
P=ss(A,B,C,D);Pcl=ss(Ac,Bc,Cc,Dc);F=ss(Af,Bf,Cf,Df);
% Open model includes TL431 feedback branch loading the 5 V rail.
% The exact return ratio at command cut: minus returned command / injected command.
L=-P(5,1);Gc=-F(1,1);
m=struct('A',A,'B',B,'C',C,'D',D,'Ac',Ac,'Bc',Bc,'Cc',Cc,'Dc',Dc, ...
 'P',P,'Pcl',Pcl,'F',F,'Gc',Gc,'L',L,'openPoles',eig(A),'poles',eig(Ac),'stable',all(real(eig(Ac))<0));
    function [dz,y,q]=fb(f,u)
        [dz,b]=aux_avg_fb(f,u(1),u(2),p);y=b.Vcs;q=struct('valid',b.valid);
    end
    function [a,b,c,d]=jac(fun,x,u)
        [~,y,q]=fun(x,u);assert(q.valid,'Operating point outside linear model region.');
        a=zeros(numel(x));b=zeros(numel(x),numel(u));c=zeros(numel(y),numel(x));d=zeros(numel(y),numel(u));
        for k=1:numel(x)
            h=rel*max(abs(x(k)),.01);dx=zeros(size(x));dx(k)=h;
            [fp,yp,qp]=fun(x+dx,u);[fm,ym,qm]=fun(x-dx,u);
            assert(qp.valid&&qm.valid,'State perturbation crosses active-region boundary.');
            a(:,k)=(fp-fm)/(2*h);c(:,k)=(yp-ym)/(2*h);
        end
        for k=1:numel(u)
            h=rel*max(abs(u(k)),.01);du=zeros(size(u));du(k)=h;
            [fp,yp,qp]=fun(x,u+du);[fm,ym,qm]=fun(x,u-du);
            assert(qp.valid&&qm.valid,'Input perturbation crosses active-region boundary.');
            b(:,k)=(fp-fm)/(2*h);d(:,k)=(yp-ym)/(2*h);
        end
    end
end
