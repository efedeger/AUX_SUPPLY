function compare_aux_compensation(p1,p2)
if nargin<1,p1=aux_avg_params;end
if nargin<2,error('Pass a second parameter struct, e.g. p2=p1; p2.C8=470e-9;');end
f=logspace(log10(max(p1.fmin,p2.fmin)),log10(min(p1.fmax,p2.fmax)),1200);
figure('Color','w','Name','Compensation comparison');tiledlayout(2,1);
a=nexttile;hold(a,'on');b=nexttile;hold(b,'on');
ps={p1,p2};ph=[];
for j=1:2
 p=ps{j};op=aux_avg_operating_point(p);m=aux_avg_linearize(p,op);met=aux_avg_metrics(m,p);
 h=squeeze(freqresp(m.L,2*pi*f));lab=sprintf('Case %d: Rcomp=%g ohm, C8=%g uF',j,p.Rcomp,p.C8*1e6);
 semilogx(a,f,20*log10(abs(h)),'LineWidth',1.5,'DisplayName',lab);
 phase=unwrap(angle(h))*180/pi;ph=[ph;phase(:)];
 semilogx(b,f,phase,'LineWidth',1.5,'DisplayName',lab);
 fprintf('%s: GM=%g dB, PM=%g deg, fc=%g Hz, stable=%d\n',lab,met.GM_dB,met.PM_deg,met.fc_Hz,met.stable);
end
set([a b],'XScale','log');grid(a,'on');grid(b,'on');yline(a,0,'--k');if max(ph)>90,yline(b,180,'--k');end;if min(ph)<-120,yline(b,-180,'--k');end
ylabel(a,'Magnitude (dB)');ylabel(b,'Phase (deg)');xlabel(b,'Frequency (Hz)');legend(a,'Location','best');
a.Toolbar.Visible='off';b.Toolbar.Visible='off';
end
