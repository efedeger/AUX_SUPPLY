function test_aux_avg()
% Regression checks for the supplied final Try10 parameter set.
p=aux_avg_params;
expected=[221.22 481.64 1610.24];
for k=1:3
    p.CTR=p.CTRlist(k); op=aux_avg_operating_point(p); m=aux_avg_linearize(p,op);
    assert(all(abs(op.y(1:5)-[4.997;3.3;15;16.456;21.04])<[.01;.001;.001;.05;.05]));
    assert(op.q.idle>.3 && m.stable);
    f=logspace(0,log10(6500),1200);
    a=aux_band_margins(m.loop{1},f);
    assert(numel(a.gainCross_Hz)==1 && abs(a.gainCross_Hz/expected(k)-1)<.03);
    % Return matrix closure identity, all three loops closed.
    for hz=[10,100,1000,5000]
        L=evalfr(m.allReturn,2j*pi*hz);
        H=evalfr(m.closed(12:14,15:17),2j*pi*hz);
        assert(norm(H+L/(eye(3)+L),'fro')<1e-5*max(1,norm(H,'fro')));
    end
    for q=1:2
        s=aux_buck_sampled(p,op,q); assert(s.stable);
        a=aux_band_margins(s.loop,logspace(0,log10(5e4),1200));
        fc=[37781 24803]; assert(numel(a.gainCross_Hz)==1 && abs(a.gainCross_Hz/fc(q)-1)<.03);
    end
end
p.CTR=6;p.C1=1e-9; op=aux_avg_operating_point(p);m=aux_avg_linearize(p,op);
assert(~m.stable,'Previous 1 nF CTR=6 case expected unstable in averaged model.');
p.C1=22e-9;op=aux_avg_operating_point(p); m=aux_avg_linearize(p,op);
assert(m.stable,'Final 22 nF CTR=6 case expected stable in averaged model.');
fprintf('Try10 regression checks passed.\n');
end
