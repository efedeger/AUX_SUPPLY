function v5=aux_avg_v5(x,f,iextra,p)
% Exact piecewise affine KCL through C4 ESR and secondary feedback network.
% x=[power states; CPL currents]. Direct conductance is instantaneous.
vk=p.VkaOffset+f(1);G=1/p.R14+1/p.R16;
if p.Rz==0
    a=vk-f(2);b=0;
elseif p.C5==0
    a=(vk-f(2))/(1+p.Rz*G);b=(p.Rz/p.R14)/(1+p.Rz*G);
else
    a=vk-f(4);b=0;
end
es=p.ESR(4); base=x(4)+es*(x(5)-x(6)-p.Iload(1)-iextra);
g=p.Gload(1)+(1-b)/p.R14;
v5=(base+es*((vk+p.Vled)/p.R17+a/p.R14))/(1+es*(g+1/p.R17));
if (v5-vk-p.Vled)/p.R17 < p.Vled/p.R12
    rr=p.R17+p.R12;
    v5=(base+es*(vk/rr+a/p.R14))/(1+es*(g+1/rr));
end
end
