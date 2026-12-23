function results=run_comp_ctr_compare(p,candidates,outdir)
% Quick compensation tuning without regenerating all analysis figures.
% Two default cases: old 1 nF C1 vs final 22 nF C1; all three CTR values.
% candidates rows = [R1 (ohm), C9 (F), C1 (F)].
if nargin<1||isempty(p),p=aux_avg_params;end
if nargin<2||isempty(candidates),candidates=[p.R1,p.C9,1e-9;p.R1,p.C9,p.C1];end
if nargin<3||isempty(outdir),outdir=fullfile(pwd,'comp_ctr_compare_try10');end
if ~exist(outdir,'dir'),mkdir(outdir);end
f=logspace(log10(p.fmin),log10(min(p.fmax,p.fsF/10)),p.nfreq);
vis='off';if p.showFigures,vis='on';end
fig=figure('Color','w','Visible',vis,'Position',[80 80 1500 720],'Name','Flyback compensation comparison');
ct=p.CTRlist(:).';t=tiledlayout(fig,2,numel(ct),'TileSpacing','compact','Padding','compact');rows={};
for k=1:numel(ct)
    ax1=nexttile(t,k);ax2=nexttile(t,k+numel(ct));hold(ax1,'on');hold(ax2,'on');
    for j=1:size(candidates,1)
        pp=p;pp.CTR=ct(k);pp.R1=candidates(j,1);pp.C9=candidates(j,2);pp.C1=candidates(j,3);
        op=aux_avg_operating_point(pp);m=aux_avg_linearize(pp,op);a=aux_band_margins(m.loop{1},f);
        lab=sprintf('R1 %.3g k, C9 %.3g n, C1 %.3g n',pp.R1/1e3,pp.C9/1e-9,pp.C1/1e-9);
        semilogx(ax1,f,a.magnitude_dB,'LineWidth',1.3,'DisplayName',lab);
        semilogx(ax2,f,a.phase_deg,'LineWidth',1.3,'DisplayName',lab);
        if isempty(a.gainCross_Hz)
            rows(end+1,:)={pp.CTR,pp.R1,pp.C9,pp.C1,NaN,NaN,max(real(m.poles)),m.stable}; %#ok<AGROW>
        else
            for n=1:numel(a.gainCross_Hz)
                rows(end+1,:)={pp.CTR,pp.R1,pp.C9,pp.C1,a.gainCross_Hz(n),a.phaseMargin_deg(n),max(real(m.poles)),m.stable}; %#ok<AGROW>
            end
        end
    end
    title(ax1,sprintf('CTR %.3g',ct(k)));grid(ax1,'on');grid(ax2,'on');
    set([ax1 ax2],'XScale','log');yline(ax1,0,'k:','HandleVisibility','off');yline(ax2,-180,'k:','HandleVisibility','off');
    ylabel(ax1,'Gain (dB)');ylabel(ax2,'Phase (deg)');xlabel(ax2,'Frequency (Hz)');legend(ax1,'Location','best','FontSize',8);
end
title(t,'Type-II candidates | both buck voltage loops remain closed');
results=cell2table(rows,'VariableNames',{'CTR','R1_ohm','C9_F','C1_F','Fc_Hz','PM_deg','MaxRealPole_per_s','Stable'});
disp(results);writetable(results,fullfile(outdir,'compensation_comparison.csv'));
if p.saveFigures
    exportgraphics(fig,fullfile(outdir,'compensation_comparison.png'),'Resolution',150);
    savefig(fig,fullfile(outdir,'compensation_comparison.fig'));
end
if ~p.showFigures,close(fig);end
end
