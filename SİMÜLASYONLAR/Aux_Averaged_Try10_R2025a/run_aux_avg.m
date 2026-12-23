function r=run_aux_avg(p,outdir)
% Complete Try10 interconnected small-signal / Bode analysis.
% MATLAB R2025a + Control System Toolbox. No PLECS / Simulink required.
% Usage: run_aux_avg;   or   r=run_aux_avg(aux_avg_params,'my_results');
if nargin<1||isempty(p),p=aux_avg_params;end
if nargin<2||isempty(outdir),outdir=fullfile(pwd,'analysis_results_try10');end
if ~exist(outdir,'dir'),mkdir(outdir);end
assert(exist('ss','file')~=0,'Control System Toolbox is required.');
f=logspace(log10(p.fmin),log10(min(p.fmax,p.fsF/10)),p.nfreq);
fl=logspace(log10(p.fmin),log10(min(p.fmaxLocal,p.fsB/10)),p.nfreq);
assert(f(end)>f(1) && fl(end)>fl(1),'Invalid frequency band.');
rail={'5 V','3.3 V','15 V','Aux15 V','21 V'};
loopNames={'Flyback 5V','Buck 3.3V','Buck 15V'};
ctrl=unique([p.CTRlist(:);p.CTR],'stable');
vl=unique([p.VinList(:);p.Vin],'stable');
lr=unique([p.loadRatioList(:);1],'stable');
counters=0; cases=struct([]); rows={}; mr={}; errs={}; nominal=0;
fprintf('\nTry10 frequency analysis: R1=%.4g ohm, C9=%.4g F, C1=%.4g F\n',p.R1,p.C9,p.C1);
for i=1:numel(vl)
for j=1:numel(lr)
for k=1:numel(ctrl)
    pp=p; pp.Vin=vl(i); pp.P=p.P*lr(j); pp.CTR=ctrl(k);
    label=sprintf('CTR %.3g | %.4g V | %.3g load',pp.CTR,pp.Vin,lr(j));
    try
        op=aux_avg_operating_point(pp); m=aux_avg_linearize(pp,op);
    catch ME
        fprintf(2,'SKIPPED %s: %s\n',label,ME.message);
        errs(end+1,:)={pp.CTR,pp.Vin,lr(j),ME.message}; %#ok<AGROW>
        continue;
    end
    counters=counters+1; n=counters;
    cases(n).p=pp; cases(n).op=op; cases(n).m=m;cases(n).label=label;
    cases(n).loadRatio=lr(j);cases(n).sampled=cell(1,2);
    % All BOTH-other-loops-closed cuts in the common averaged bandwidth.
    for q=1:3
        a=aux_band_margins(m.loop{q},f);cases(n).a{q}=a;
        mr=append_margins(mr,label,loopNames{q},'coupled averaged',a, ...
             nnz(real(m.cutPoles{q})>1e-6),m.stable);
    end
    % Local stiff-input buck checks above the slow flyback bandwidth.
    for q=1:2
        a=aux_band_margins(m.localLoop{q},fl);cases(n).local{q}=a;
        mr=append_margins(mr,label,loopNames{q+1},'local averaged',a,NaN,all(real(m.localPoles{q})<0));
        if p.sampledBuck
            try
                ssb=aux_buck_sampled(pp,op,q); 
                cases(n).sampled{q}=ssb;
                a=aux_band_margins(ssb.loop,fl);cases(n).sa{q}=a;
                mr=append_margins(mr,label,loopNames{q+1},'local sampled',a,NaN,ssb.stable);
            catch ME
                warning('Local sampled check %s %s: %s',label,loopNames{q+1},ME.message);
                errs(end+1,:)={pp.CTR,pp.Vin,lr(j),sprintf('%s sampled: %s',loopNames{q+1},ME.message)}; %#ok<AGROW>
            end
        end
    end
    rows(end+1,:)={label,pp.CTR,pp.Vin,lr(j),op.y(1),op.y(2),op.y(3),op.y(4),op.y(5), ...
        op.duty(1),op.duty(2),op.duty(3),op.q.idle,op.q.Ipk,op.cmd(1),op.cmd(2),op.cmd(3), ...
        op.q.EN(1),op.q.EN(2),op.valleyB(1),op.valleyB(2),max(real(m.poles)),m.stable}; %#ok<AGROW>
    fprintf('%s: 5V %.5f, 3V3 %.5f, 15V %.5f, Aux %.4f, 21V %.4f; max Re(pole) %.3g (1/s)\n', ...
      label,op.y(1:5),max(real(m.poles)));
    if abs(pp.CTR-p.CTR)<1e-12 && abs(pp.Vin-p.Vin)<1e-9 && lr(j)==1,nominal=n;end
end
end
end
assert(~isempty(cases),'No active operating points. Check parameter ranges.');
if nominal==0,nominal=1;warning('Nominal point unavailable; plotting first valid case.');end
op=cases(nominal).op; m=cases(nominal).m; pp=cases(nominal).p;
optab=cell2table(rows,'VariableNames',{'Case','CTR','Vin_V','LoadRatio','V5_V','V3p3_V','V15_V','VAux_V','V21_V', ...
 'DutyFly','Duty3p3','Duty15','FlyIdleFraction','PrimaryPeak_A','CS_V','COMP3p3_V','COMP15_V', ...
 'EN3p3_V','EN15_V','Buck3p3Valley_A','Buck15Valley_A','MaxRealPole_per_s','AveragedStable'});
mtab=cell2table(mr,'VariableNames',{'Case','Loop','Method','Crossing','Frequency_Hz','Margin','Unit', ...
    'BandMax_Hz','Cut_RHP_Poles','ClosedStable'});
writetable(optab,fullfile(outdir,'operating_points.csv'));
writetable(mtab,fullfile(outdir,'loop_margins.csv'));
if ~isempty(errs)
    writetable(cell2table(errs,'VariableNames',{'CTR','Vin','LoadRatio','Error'}),fullfile(outdir,'skipped_cases.csv'));
elseif exist(fullfile(outdir,'skipped_cases.csv'),'file')
    delete(fullfile(outdir,'skipped_cases.csv'));
end
disp(mtab(strcmp(mtab.Crossing,'gain'),{'Case','Loop','Method','Frequency_Hz','Margin','Unit','ClosedStable'}));
% All pole locations; no minreal cancellation is used to declare stability.
pol={}; spl={};
for n=1:numel(cases)
    z=cases(n).m.poles;
    for j=1:numel(z)
        pol(end+1,:)={cases(n).label,real(z(j)),imag(z(j)),abs(imag(z(j)))/(2*pi),-real(z(j))/max(abs(z(j)),realmin)}; %#ok<AGROW>
    end
    for j=1:2
        if ~isempty(cases(n).sampled{j})
            sb=cases(n).sampled{j};
            for q=1:numel(sb.poles)
                spl(end+1,:)={cases(n).label,loopNames{j+1},real(sb.poles(q)),imag(sb.poles(q)),abs(sb.poles(q)),sb.rippleV}; %#ok<AGROW>
            end
        end
    end
end
poleTable=cell2table(pol,'VariableNames',{'Case','Real_per_s','Imag_per_s','ModeFrequency_Hz','Damping'});
writetable(poleTable,fullfile(outdir,'closed_poles.csv'));
if ~isempty(spl)
    writetable(cell2table(spl,'VariableNames',{'Case','Loop','Real_z','Imag_z','Abs_z','Ripple_Vpp'}),fullfile(outdir,'local_sampled_poles.csv'));
end
% All-case loop data, including sampled local models.
loopdata=[];
for n=1:numel(cases)
    for q=1:3
        loopdata=[loopdata; packloop(n,q,1,f,cases(n).a{q})]; %#ok<AGROW>
    end
    for q=1:2
        loopdata=[loopdata;packloop(n,q+1,2,fl,cases(n).local{q})]; %#ok<AGROW>
        if ~isempty(cases(n).sampled{q})
            loopdata=[loopdata;packloop(n,q+1,3,fl,cases(n).sa{q})]; %#ok<AGROW>
        end
    end
end
writetable(array2table(loopdata,'VariableNames',{'CaseIndex','LoopIndex','MethodIndex','Frequency_Hz','Magnitude_dB','Phase_deg'}),fullfile(outdir,'loop_frequency_response.csv'));
% Nominal full FRFs, all inputs to five rails; preserve real + imaginary.
export_frf(m.closed(1:5,:),f,m.inputNames,rail,fullfile(outdir,'closed_rail_frf.csv'));
export_frf(m.open(1:5,15:17),f,m.inputNames(15:17),rail,fullfile(outdir,'current_command_to_rail_frf.csv'));
export_frf(m.duty(1:5,[1 15:17]),f,{'Vin','DutyFly','Duty3p3','Duty15'},rail,fullfile(outdir,'duty_plant_frf.csv'));
export_frf(m.allReturn,f,loopNames,loopNames,fullfile(outdir,'return_matrix_frf.csv'));
% Plot three interconnected loops with CTR comparison.
fig=newfig(p,'Coupled voltage loops',[80 80 1640 780]);
t=tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
for q=1:3
    ax1=nexttile(t,q);ax2=nexttile(t,3+q);hold(ax1,'on');hold(ax2,'on');
    % Keep plots readable in large operating point sweeps: nominal Vin/load only.
    selected=find(arrayfun(@(c)abs(c.p.Vin-pp.Vin)<1e-9&&c.loadRatio==cases(nominal).loadRatio,cases)); 
    for n=selected(:).'
        a=cases(n).a{q}; name=sprintf('CTR %.3g',cases(n).p.CTR);
        semilogx(ax1,f,a.magnitude_dB,'DisplayName',name,'LineWidth',1.3);
        semilogx(ax2,f,a.phase_deg,'DisplayName',name,'LineWidth',1.3);
    end
    style(ax1,'Gain (dB)',loopNames{q});style(ax2,'Phase (deg)','');
    yline(ax1,0,'k:','HandleVisibility','off');yline(ax2,-180,'k:','HandleVisibility','off');
    legend(ax1,'Location','best');
end
title(t,sprintf('Interconnected voltage return ratios | other two loops closed | %.4g V, %.3g load',pp.Vin,cases(nominal).loadRatio));
saveplot(fig,outdir,'01_coupled_loop_gain',p);
% Local buck high-frequency extension, sampled vs average vs full (valid band).
fig=newfig(p,'Local buck loop gain',[90 90 1300 770]);
t=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
for q=1:2
    ax1=nexttile(t,q);ax2=nexttile(t,2+q);hold(ax1,'on');hold(ax2,'on');
    a=cases(nominal).local{q};
    semilogx(ax1,fl,a.magnitude_dB,'--','LineWidth',1.2,'DisplayName','Local averaged');
    semilogx(ax2,fl,a.phase_deg,'--','LineWidth',1.2,'DisplayName','Local averaged');
    a=cases(nominal).a{q+1};
    semilogx(ax1,f,a.magnitude_dB,'LineWidth',1.6,'DisplayName','Coupled averaged');
    semilogx(ax2,f,a.phase_deg,'LineWidth',1.6,'DisplayName','Coupled averaged');
    if ~isempty(cases(nominal).sampled{q})
        a=cases(nominal).sa{q};
        semilogx(ax1,fl,a.magnitude_dB,':','LineWidth',1.7,'DisplayName','Local sampled-data');
        semilogx(ax2,fl,a.phase_deg,':','LineWidth',1.7,'DisplayName','Local sampled-data');
    end
    style(ax1,'Gain (dB)',loopNames{q+1});style(ax2,'Phase (deg)','');
    yline(ax1,0,'k:','HandleVisibility','off');yline(ax2,-180,'k:','HandleVisibility','off');
    xline(ax1,f(end),'k:','Flyback f_s/10','HandleVisibility','off');xline(ax2,f(end),'k:','HandleVisibility','off');
    legend(ax1,'Location','best');
end
title(t,'Local buck supply held AC-stiff above coupled frequency band');
saveplot(fig,outdir,'02_buck_loop_extension',p);
% Open voltage-loop command and explicit duty plants.
group_bode(m.open(1:5,15:17),f,rail,{'CS flyback','COMP buck 3.3','COMP buck 15'}, ...
 'Current-command to rail | all voltage loops opened (V/V)',p,outdir,'03_current_command_to_rails');
group_bode(m.duty(1:5,15:17),f,rail,{'D flyback','D buck 3.3','D buck 15'}, ...
 'Duty to rail | current commands bypassed (V per unit duty)',p,outdir,'04_duty_to_rails');
group_bode(m.closed(1:5,2:4),f,rail,{'TL431 reference','Buck 3.3 reference','Buck 15 reference'}, ...
 'Closed-loop reference tracking and cross-coupling (V/V)',p,outdir,'05_closed_reference_to_rails');
group_bode(m.closed(1:5,6:9),f,rail,{'5 V load','3.3 V load','15 V load','Aux load'}, ...
 'Closed-loop load power to rail (V/W)',p,outdir,'06_power_load_to_rails');
group_bode(m.closed(1:5,10:14),f,rail,{'5 V','3.3 V','15 V','Aux','21 V'}, ...
 'Closed-loop added load current to rail (V/A; negative of output impedance)',p,outdir,'07_output_impedance_and_cross');
group_bode(m.closed(1:5,5),f,rail,{'CTR'}, ...
 'Closed-loop CTR to rails (V per CTR unit)',p,outdir,'08_CTR_to_rails');
group_bode([m.closed(1:5,1),m.duty(1:5,1)],f,rail,{'Closed current-mode','Open fixed duty'}, ...
 'DC bus line-to-rail (V/V) | ideal current-mode closed gain is zero',p,outdir,'09_line_to_rails');
% Full 3x3 loop-interaction sensitivity; command perturbations all in volts.
L=freqresp(m.allReturn,2*pi*f); ms=zeros(size(f)); returnDiff=ms;
for j=1:numel(f)
    s=svd(eye(3)+L(:,:,j));returnDiff(j)=min(s);ms(j)=1/max(min(s),realmin);
end
fig=newfig(p,'Interaction and poles',[100 100 1280 660]);t=tiledlayout(fig,1,2,'TileSpacing','compact');
ax=nexttile(t);semilogx(ax,f,20*log10(ms),'LineWidth',1.4);grid(ax,'on');
xlabel(ax,'Frequency (Hz)');ylabel(ax,'20 log10 max singular value (dB)');
title(ax,'S = (I+L)^{-1}, command sensitivity');
ax=nexttile(t);hold(ax,'on');
for n=selected(:).'
    z=cases(n).m.poles; keep=abs(z)<=2*pi*f(end);
    plot(ax,real(z(keep)),imag(z(keep)),'x','MarkerSize',8,'DisplayName',sprintf('CTR %.3g',cases(n).p.CTR));
end
xline(ax,0,'k:','HandleVisibility','off');grid(ax,'on');legend(ax,'Location','best');
xlabel(ax,'Real (1/s)');ylabel(ax,'Imaginary (rad/s)');title(ax,'Closed poles inside common analysis band');
title(t,'Interconnection checks (all poles also in CSV)');
saveplot(fig,outdir,'10_interaction_and_poles',p);
writetable(table(f(:),ms(:),returnDiff(:),'VariableNames',{'Frequency_Hz','MaxSingularSensitivity','MinSingularReturnDifference'}),fullfile(outdir,'interaction.csv'));
r=struct('cases',cases,'nominalIndex',nominal,'f_Hz',f,'fLocal_Hz',fl,'operatingPoints',optab,'margins',mtab,'poles',poleTable);
save(fullfile(outdir,'try10_bode_results.mat'),'r','p','-v7');
fprintf('\nSaved Bode figures, CSV and full models to %s\n',outdir);
fprintf('Coupled model validity band: %.3g to %.3g Hz. Local bucks: %.3g to %.3g Hz.\n',f(1),f(end),fl(1),fl(end));
fprintf('Closed-loop current-mode Vin rejection is idealized; no switching beat/startup results inferred.\n');
end

function rows=append_margins(rows,label,lname,method,a,nrhp,stable)
if isempty(a.gainCross_Hz)
    rows(end+1,:)={label,lname,method,'no gain crossing in band',NaN,NaN,'deg',a.band_Hz(2),nrhp,stable};
else
    for k=1:numel(a.gainCross_Hz)
        rows(end+1,:)={label,lname,method,'gain',a.gainCross_Hz(k),a.phaseMargin_deg(k),'deg',a.band_Hz(2),nrhp,stable}; %#ok<AGROW>
    end
end
if isempty(a.phaseCross_Hz)
    rows(end+1,:)={label,lname,method,'no phase crossing in band',NaN,NaN,'dB',a.band_Hz(2),nrhp,stable};
else
    for k=1:numel(a.phaseCross_Hz)
        rows(end+1,:)={label,lname,method,'phase',a.phaseCross_Hz(k),a.gainMargin_dB(k),'dB',a.band_Hz(2),nrhp,stable}; %#ok<AGROW>
    end
end
end

function v=packloop(n,q,m,f,a)
N=numel(f);v=[n*ones(N,1),q*ones(N,1),m*ones(N,1),f(:),a.magnitude_dB(:),a.phase_deg(:)];
end

function export_frf(sys,f,in,out,path)
H=freqresp(sys,2*pi*f); rows={};
for j=1:size(H,2)
for i=1:size(H,1)
    h=reshape(H(i,j,:),[],1); z=abs(h);
    % Zero / below numerical threshold: no meaningful phase.
    ph=unwrap(angle(h))*180/pi;ph(z<1e-12)=NaN;md=20*log10(z);
    M=numel(f);
    rows=[rows;[repmat(out(i),M,1),repmat(in(j),M,1),num2cell([f(:),real(h),imag(h),md,ph])]]; %#ok<AGROW>
end
end
writetable(cell2table(rows,'VariableNames',{'Output','Input','Frequency_Hz','Real','Imag','Magnitude_dB','Phase_deg'}),path);
end

function fig=newfig(p,n,pos)
vis='off';if p.showFigures,vis='on';end
fig=figure('Name',n,'Color','w','Visible',vis,'Position',pos,'NumberTitle','off');
end

function style(ax,y,t)
set(ax,'XScale','log');grid(ax,'on');xlabel(ax,'Frequency (Hz)');ylabel(ax,y);title(ax,t);
end

function saveplot(fig,outdir,n,p)
if p.saveFigures
    exportgraphics(fig,fullfile(outdir,[n,'.png']),'Resolution',150);
    savefig(fig,fullfile(outdir,[n,'.fig']));
end
if ~p.showFigures,close(fig);end
end

function group_bode(sys,f,out,in,heading,p,outdir,name)
n=numel(in);
fig=newfig(p,heading,[60 60 min(1900,max(900,380*n)) 770]); 
t=tiledlayout(fig,2,n,'TileSpacing','compact','Padding','compact');
H=freqresp(sys,2*pi*f);
for j=1:n
    ax1=nexttile(t,j); ax2=nexttile(t,n+j); hold(ax1,'on');hold(ax2,'on');
    for i=1:numel(out)
        v=reshape(H(i,j,:),[],1); mag=abs(v);
        if max(mag)<1e-12
            semilogx(ax1,f,-240*ones(size(f)),':','DisplayName',[out{i},' (zero/floor)']);
            continue;
        end
        ph=unwrap(angle(v))*180/pi; ph(mag<1e-12)=NaN;
        semilogx(ax1,f,20*log10(max(mag,1e-12)),'LineWidth',1.1,'DisplayName',out{i});
        semilogx(ax2,f,ph,'LineWidth',1.1,'DisplayName',out{i});
    end
    style(ax1,'Gain (dB)',in{j});style(ax2,'Phase (deg)','');
    if j==1,legend(ax1,'Location','best','FontSize',8);end
end
title(t,heading);saveplot(fig,outdir,name,p);
end
