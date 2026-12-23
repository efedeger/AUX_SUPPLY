function tab=sweep_aux_avg(p)
% Line and load factors, illustrative CTR sweep; valid flag is crucial.
if nargin<1,p=aux_avg_params;end
rows=[];
for vin=[292.7 325 357.8]
 for lf=[.5 1]
  for ctr=[.5 1.25 3 6]
   pp=p;pp.Vin=vin;pp.CTR=ctr;pp.Pcpl=p.Pcpl*lf;pp.Gload=p.Gload*lf;pp.Iload=p.Iload*lf;
   try
    op=aux_avg_operating_point(pp);m=aux_avg_linearize(pp,op);t=aux_avg_metrics(m,pp);
    rows(end+1,:)=[vin lf ctr op.y(1:3).' op.q.Ipk op.q.duty op.q.idleDuty t.GM_dB t.PM_deg t.fc_Hz t.stable t.outsideBand 1]; %#ok<AGROW>
   catch ME
    fprintf('Invalid corner: Vin=%g load=%g CTR=%g: %s\n',vin,lf,ctr,ME.message);
    rows(end+1,:)=[vin lf ctr nan(1,11) 0]; %#ok<AGROW>
   end
  end
 end
end
tab=array2table(rows,'VariableNames',{'Vin_V','LoadFactor','CTR','V5','V20','Vaux','Ipk','Duty','Idle','GM_dB','PM_deg','fc_Hz','Stable','OutsideBand','Valid'});
disp(tab);writetable(tab,'aux_corner_sweep.csv');
end
