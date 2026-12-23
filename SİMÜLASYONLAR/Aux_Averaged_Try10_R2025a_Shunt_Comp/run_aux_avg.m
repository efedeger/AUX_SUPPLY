function r=run_aux_avg(p,outdir)
% MATLAB R2025a + Control System Toolbox. Run: r = run_aux_avg;
% Exactly two figures: duty-to-rails and the TL431 A/B comparison.
% Before running, select this folder as MATLAB Current Folder.
if nargin<1 || isempty(p), p=aux_avg_params(); end
if nargin<2 || isempty(outdir), outdir=fullfile(pwd,'results_duty_TL431'); end
assert(isfield(p,'Cold'),'Wrong parameter file on path. Select the new Try10_Duty_TL431 folder.');
assert(all([p.Cold,p.C1,p.C9,p.R1,p.CTR,p.fmin]>0),'Use positive component values, CTR and fmin.');
if p.saveFigures && ~isfolder(outdir), mkdir(outdir); end
fmax=min(p.fsF/10,p.fmax);
assert(fmax>p.fmin,'Invalid common analysis band.');
f=logspace(log10(p.fmin),log10(fmax),p.nfreq).';
p.singleCap=false;
op=aux_avg_operating_point(p); m=aux_avg_linearize(p,op);
% Same three physical duty injections and all five measured rails as Try10 04.
% All duty commands independent; the sensing network remains an electrical load.
G=m.duty(1:5,m.nw+(1:3));
r=struct('p',p,'op',op,'f_Hz',f,'Gd',G);
H=freqresp(G,2*pi*f);
assert(all(isfinite(H(:))),'Nonfinite duty response.');
rails={'5 V','3.3 V','15 V','Aux','21 V'};
dnames={'Flyback duty','3.3 V buck duty','15 V buck duty'};
colors=[0 .38 .69;.85 .32 .06;.06 .54 .38;.52 .29 .73;.74 .48 .03];
fig=makefig(p,'01 - Duty to Vout');
t=tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
for j=1:3
    [a,b]=panel(t,j,f,dnames{j},'Gain (dB re 1 V/duty)');
    for k=1:5
        h=reshape(H(k,j,:),[],1);
        ph=unwrap(angle(h))*180/pi;ph(abs(h)<1e-12)=NaN;
        trace(a,b,f,20*log10(max(abs(h),1e-12)),ph,colors(k,:),'-',rails{k},1.45);
    end
    legend(a,'Location','best','NumColumns',2);
end
title(t,sprintf('Duty to Vout  |  independent duty inputs  |  %.4g V DC, CTR %.3g',p.Vin,p.CTR));
finish(fig,p,outdir,'01_duty_to_Vout');
if ~p.compareTL431, return; end

% Exact topology change. Same power stage, TL431 finite gain, primary RC,
% optocoupler, loading, buck loops and bias. No 1 mOhm approximation.
old=p;old.singleCap=true;
op0=aux_avg_operating_point(old); m0=aux_avg_linearize(old,op0);
assert(numel(op0.x)==23 && numel(op.x)==24);
assert(norm(op0.y(1:5)-op.y(1:5),inf)<1e-6,'Different bias points.');
fz=1/(2*pi*p.R1*p.C9);
fp=(p.C9+p.C1)/(2*pi*p.R1*p.C9*p.C1);
fm=sqrt(fz*fp); lead=asind((fp-fz)/(fp+fz));
z0=tf(1,[p.Cold 0]);
z2=tf([p.R1*p.C9 1],[p.R1*p.C9*p.C1 p.C9+p.C1 0]);
% Network-only trace may be extended beyond the averaged plant band.
fzgrid=logspace(log10(min(f(1),fz/10)),log10(max(f(end),fp*10)),p.nfreq).';
r.network=struct('oldZ',z0,'typeIIZ',z2,'zero_Hz',fz,'pole_Hz',fp, ...
    'peakLead_Hz',fm,'peakLead_deg',lead,'lowFreqChange_dB',20*log10(p.Cold/(p.C9+p.C1)));
r.single=comparecase(m0,f); r.typeII=comparecase(m,f);
r.oldOperatingPoint=op0;
fprintf('\nTL431 passive K-REF impedance (not the entire control loop)\n');
fprintf('Single C: %.5g uF, pole at 0 Hz, no finite zero.\n',p.Cold*1e6);
fprintf('Type II: poles at 0 and %.4f Hz; zero at %.4f Hz.\n',fp,fz);
fprintf('Ideal max phase lift %.2f deg at %.2f Hz; low-f |Z| change %+.2f dB.\n',lead,fm,r.network.lowFreqChange_dB);
fprintf('Common primary R22-C10 impedance zero: %.3f Hz.\n',1/(2*pi*p.R22*p.C10));
printcase('Single C',r.single); printcase('Type II',r.typeII);
if f(1)<=100 && f(end)>=100
    r.change100Hz_dB=20*log10(abs(evalfr(r.typeII.ctrTo5,2i*pi*100)/evalfr(r.single.ctrTo5,2i*pi*100)));
    fprintf('Change in |V5/CTR| at 100 Hz: %+.2f dB\n',r.change100Hz_dB);
end
fig=makefig(p,'02 - TL431 comparison');
t=tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
head={'K-REF network impedance','Flyback loop gain (bucks closed)','Closed loop: CTR to 5 V'};
yl={'Magnitude (dB re 1 ohm)','Gain (dB)','Magnitude (dB re 1 V/CTR)'};
models={z0,r.single.loop,r.single.ctrTo5;z2,r.typeII.loop,r.typeII.ctrTo5};
labels={sprintf('Single C: %.4g uF',p.Cold*1e6),sprintf('Type II: %.4g kOhm / %.4g nF / %.4g nF',p.R1/1e3,p.C9*1e9,p.C1*1e9)};
cc=[.36 .40 .48;0 .42 .73];st={'--','-'};
for j=1:3
    ff=f;if j==1,ff=fzgrid;end
    [a,b]=panel(t,j,ff,head{j},yl{j});
    for k=1:2
        h=reshape(freqresp(models{k,j},2*pi*ff),[],1);
        ph=unwrap(angle(h))*180/pi;
        % Place both loop phase branches near -180 around crossover.
        % This changes only the phase display, not the complex response.
        if j==2
            [~,ix]=min(abs(20*log10(max(abs(h),realmin))));
            ph=ph-360*round((ph(ix)+180)/360);
        elseif j==3
            ph=ph-360*round((ph(end)+180)/360);
        end
        trace(a,b,ff,20*log10(max(abs(h),1e-15)),ph,cc(k,:),st{k},labels{k},1.8);
    end
    if j==1
        xline(a,fz,':',sprintf('Zero %.2f Hz',fz),'HandleVisibility','off');
        xline(a,fp,':',sprintf('Pole %.2f Hz',fp),'HandleVisibility','off');
        xline(b,fz,':','HandleVisibility','off'); xline(b,fp,':','HandleVisibility','off');
        plot(b,fm,-90+lead,'o','Color',cc(2,:),'MarkerFaceColor',cc(2,:),'HandleVisibility','off');
        legend(a,'Location','southwest','FontSize',8);
    elseif j==2
        yline(a,0,':','HandleVisibility','off');yline(b,-180,':','HandleVisibility','off');
        rr={r.single,r.typeII};
        for k=1:2
            gc=rr{k}.margins.gainCross_Hz;
            for kk=1:numel(gc)
                plot(a,gc(kk),0,'o','MarkerFaceColor',cc(k,:),'Color',cc(k,:),'HandleVisibility','off');
            end
        end
    end
end
title(t,sprintf('TL431 comparison  |  %.4g V DC, CTR %.3g  |  same primary RC and power stage',p.Vin,p.CTR));
finish(fig,p,outdir,'02_TL431_singleC_vs_TypeII');
if p.saveFigures, fprintf('PNG and FIG files saved in %s\n',outdir);end
end

function a=comparecase(m,f)
a.loop=m.loop{1};
a.ctrTo5=m.closed(1,5);
a.margins=aux_band_margins(a.loop,f);
a.closedPoles=m.poles;a.stable=m.stable;
a.maxRealPole=max(real(m.poles));
end
function printcase(name,q)
fprintf('\n%s: max Re(closed poles) %.4g 1/s; stable = %d\n',name,q.maxRealPole,q.stable);
a=q.margins;
if isempty(a.gainCross_Hz),fprintf('No 0 dB crossing in analysis band.\n');end
for k=1:numel(a.gainCross_Hz)
    fprintf('  fc = %.3f Hz, local PM = %.2f deg\n',a.gainCross_Hz(k),a.phaseMargin_deg(k));
end
end
function fig=makefig(p,n)
vis='off';if p.showFigures,vis='on';end
fig=figure('Name',n,'Visible',vis,'NumberTitle','off','Color','w','Units','normalized','Position',[.045 .10 .91 .76]);
if exist('theme','file')==2, theme(fig,'light'); end
end
function [a,b]=panel(t,j,f,head,yl)
a=nexttile(t,j);b=nexttile(t,j+3);
for ax=[a b]
    hold(ax,'on');set(ax,'XScale','log','XLim',f([1 end]).','Color','w','XColor',[.16 .20 .26], ...
      'YColor',[.16 .20 .26],'GridAlpha',.17,'FontSize',10,'Box','on');grid(ax,'on');
end
title(a,head);ylabel(a,yl);ylabel(b,'Phase (deg)');xlabel(b,'Frequency (Hz)');
end
function trace(a,b,f,md,ph,col,sty,n,lw)
semilogx(a,f,md,'LineStyle',sty,'Color',col,'LineWidth',lw,'DisplayName',n);
semilogx(b,f,ph,'LineStyle',sty,'Color',col,'LineWidth',lw,'DisplayName',n);
end
function finish(fig,p,outdir,n)
drawnow;
if p.saveFigures
    exportgraphics(fig,fullfile(outdir,[n '.png']),'Resolution',160);
    savefig(fig,fullfile(outdir,[n '.fig']));
end
if ~p.showFigures,close(fig);end
end
