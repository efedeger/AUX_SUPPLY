function r=analyze_aux_avg(p,outdir)
% MATLAB R2025a + Control System Toolbox; PLECS is not needed.
if nargin<1||isempty(p),p=aux_avg_params;end
if nargin<2,outdir=fullfile(fileparts(mfilename('fullpath')),'analysis_results');end
if ~exist(outdir,'dir'),mkdir(outdir);end
op=aux_avg_operating_point(p);m=aux_avg_linearize(p,op);met=aux_avg_metrics(m,p);
P=m.P;Pcl=m.Pcl;L=m.L; Gc=m.Gc; Tref=Pcl(1:4,2);
f=logspace(log10(p.fmin),log10(p.fmax),p.nfreq);assert(f(end)>f(1));w=2*pi*f;
fname={'01_Peak_command_to_outputs','02_Compensator','03_Voltage_loop_gain', ...
 '04_Reference_to_outputs','05_Line_to_outputs','06_Load_to_outputs','07_Other_loads_to_outputs'};
titles={'Open outer loop: peak command to outputs','Isolated feedback: -Vcs / V5', ...
 'Exact voltage-loop return ratio','Closed loop: equivalent reference to outputs', ...
 'Closed loop: input voltage to outputs','Closed loop: 5 V load current to outputs', ...
 'Closed loop: 20 V and Aux load current to outputs'};
models={{P(1,1),P(4,1),P(2,1),P(3,1)},{Gc},{L}, ...
 {Pcl(1,2),Pcl(2,2),Pcl(3,2)},{Pcl(1,1),Pcl(2,1),Pcl(3,1)}, ...
 {Pcl(1,3),Pcl(2,3),Pcl(3,3)}, ...
 {Pcl(1,4),Pcl(2,4),Pcl(3,4),Pcl(1,5),Pcl(2,5),Pcl(3,5)}};
labs={{'5 V post CLC','5 V pre CLC','20 V','Aux'},{'Isolated feedback'},{'Return ratio'}, ...
 {'5 V','20 V','Aux'},{'5 V','20 V','Aux'},{'5 V','20 V','Aux'}, ...
 {'20 load to 5','20 load to 20','20 load to Aux','Aux load to 5','Aux load to 20','Aux load to Aux'}};
for j=1:numel(models)
    gs=models{j}; data=f(:);
    fig=figure('Name',titles{j},'Color','w','Visible',onoff(p.showFigures));
    tiledlayout(2,1);ax1=nexttile;hold(ax1,'on');ax2=nexttile;hold(ax2,'on');names={'Frequency_Hz'};
    for k=1:numel(gs)
        h=squeeze(freqresp(gs{k},w));h=h(:);
        mag=20*log10(max(abs(h),realmin));phase=unwrap(angle(h))*180/pi;
        if max(abs(h))<1e-14,phase(:)=NaN;end
        semilogx(ax1,f,mag,'LineWidth',1.4,'DisplayName',labs{j}{k});
        semilogx(ax2,f,phase,'LineWidth',1.4,'DisplayName',labs{j}{k});
        data=[data,mag,phase]; %#ok<AGROW>
        lab=matlab.lang.makeValidName(labs{j}{k});names=[names,{[lab '_dB'],[lab '_deg']}]; %#ok<AGROW>
    end
    set([ax1 ax2],'XScale','log','Color','w','XColor','k','YColor','k');
    grid(ax1,'on');grid(ax2,'on');xlim(ax1,[f(1),f(end)]);xlim(ax2,[f(1),f(end)]);
    title(ax1,titles{j},'Color','k');ylabel(ax1,'Magnitude (dB)','Color','k');
    ylabel(ax2,'Phase (deg)','Color','k');xlabel(ax2,'Frequency (Hz)','Color','k');
    if numel(gs)>1,legend(ax1,'Location','best','Color','w','TextColor','k');end
    if j==3
        yline(ax1,0,'--k');
        if max(phase)>90,yline(ax2,180,'--k');end
        if min(phase)<-120,yline(ax2,-180,'--k');end
    end
    if p.fmax>p.fs/10,xline(ax1,p.fs/10,':r','Fs/10');xline(ax2,p.fs/10,':r');end
    ax1.Toolbar.Visible='off';ax2.Toolbar.Visible='off';drawnow;
    exportgraphics(fig,fullfile(outdir,[fname{j} '.png']),'Resolution',180);
    savefig(fig,fullfile(outdir,[fname{j} '.fig']));
    writetable(array2table(data,'VariableNames',names),fullfile(outdir,[fname{j} '.csv']));
    if ~p.showFigures,close(fig);end
end
mt=table(met.GM_dB,met.PM_deg,met.fc_Hz,met.fgm_Hz,met.stable,met.outsideBand,met.openRHP,met.openMarginal, ...
 'VariableNames',{'GM_dB','PM_deg','fc_Hz','GM_frequency_Hz','InternallyStable','OutsideFs10','OpenRHP','OpenMarginal'});
writetable(mt,fullfile(outdir,'margins.csv'));
mm=met.allMargins;
fg=mm.GMFrequency(:)/(2*pi);gm=20*log10(mm.GainMargin(:));
fp=mm.PMFrequency(:)/(2*pi);pm=mm.PhaseMargin(:);
writetable(table(fg,gm,fg<=p.fs/10,'VariableNames',{'Frequency_Hz','GM_dB','InFs10'}),fullfile(outdir,'all_gain_margins.csv'));
writetable(table(fp,pm,fp<=p.fs/10,'VariableNames',{'Frequency_Hz','PM_deg','InFs10'}),fullfile(outdir,'all_phase_margins.csv'));
writetable(table(real(m.openPoles),imag(m.openPoles),'VariableNames',{'Real_per_s','Imag_per_s'}),fullfile(outdir,'open_loop_poles.csv'));
writetable(table(real(m.poles),imag(m.poles),'VariableNames',{'Real_per_s','Imag_per_s'}),fullfile(outdir,'closed_loop_poles.csv'));
fprintf('V5=%.6f V, V20=%.4f V, Vaux=%.4f V\n',op.y(1:3));
fprintf('Vcomp=%.4f V, Vcs=%.4f V, Iled=%.3f mA, Ik=%.3f mA, Ic=%.3f mA\n',op.y(6),op.y(5),op.y(7:9)*1e3);
fprintf('Ipk=%.5f A, D=%.3f%%, Ddemag=%.3f%%, Didle=%.3f%%\n',op.q.Ipk,100*op.q.duty,100*op.q.demagDuty,100*op.q.idleDuty);
fprintf('GM=%.3f dB, PM=%.3f deg, fc=%.3f Hz, stable=%d\n',met.GM_dB,met.PM_deg,met.fc_Hz,met.stable);
fprintf('Open-loop RHP poles=%d, marginal poles=%d\n',met.openRHP,met.openMarginal);
for k=1:numel(fp),fprintf('  Unity crossing: %.3f Hz, PM=%.3f deg\n',fp(k),pm(k));end
for k=1:numel(fg),fprintf('  Phase crossing: %.3f Hz, GM=%.3f dB\n',fg(k),gm(k));end
if met.openRHP>0,warning('Open loop has RHP poles: interpret all margins with Nyquist and closed poles, not simple GM/PM rules.');end
if ~met.stable,warning('Closed loop has RHP or marginal internal poles.');end
if met.outsideBand,warning('A margin lies outside the conservative Fs/10 averaged-model band.');end
r=m;r.p=p;r.op=op;r.metrics=met;r.margins=met.allMargins;r.marginTable=mt;r.Tref=Tref;r.f=f;
if m.stable,r.bandwidth_Hz=bandwidth(Tref(1,1))/(2*pi);else,r.bandwidth_Hz=NaN;end
save(fullfile(outdir,'aux_avg_analysis.mat'),'r');
end
function s=onoff(b)
if b,s='on';else,s='off';end
end
