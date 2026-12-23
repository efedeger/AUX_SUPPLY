function results=test_aux_comp_rc()
% Regression: original and two series RC cases, including both optional RC states.
p0=aux_avg_params;
q=p0;q.Rcomp=220;q.C8=10e-6;
r=p0;r.Rcomp=680;r.C8=1e-6;
t=q;t.Rz=220;t.C5=10e-9;
pCases={p0,q,r,t};
results=cell(size(pCases));
for j=1:numel(pCases)
    p=pCases{j};
    fprintf('Testing case %d\n',j);
    results{j}=test_aux_avg(p);
end
end
