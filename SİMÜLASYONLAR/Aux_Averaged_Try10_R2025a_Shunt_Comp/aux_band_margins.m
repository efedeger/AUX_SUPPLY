function a=aux_band_margins(sys,f)
% All detected crossings, only in the requested frequency band.
% Uses interpolation in log frequency (grid resolution p.nfreq).
h=reshape(freqresp(sys,2*pi*f),[],1);
md=20*log10(max(abs(h),realmin)); ph=unwrap(angle(h))*180/pi;
f=f(:); lf=log10(f);
gc=[]; pm=[]; pc=[]; gm=[];
for j=1:numel(f)-1
    if md(j)==0 || md(j)*md(j+1)<0
        t=-md(j)/(md(j+1)-md(j)); if ~isfinite(t),t=0;end
        gc(end+1,1)=10^(lf(j)+t*(lf(j+1)-lf(j))); %#ok<AGROW>
        phase=ph(j)+t*(ph(j+1)-ph(j));
        pm(end+1,1)=mod(phase,360)-180; %#ok<AGROW>
    end
end
targets=180+360*(ceil((min(ph)-180)/360):floor((max(ph)-180)/360));
for tar=targets
    for j=1:numel(f)-1
        if ph(j)==tar || (ph(j)-tar)*(ph(j+1)-tar)<0
            t=(tar-ph(j))/(ph(j+1)-ph(j));if ~isfinite(t),t=0;end
            pc(end+1,1)=10^(lf(j)+t*(lf(j+1)-lf(j))); %#ok<AGROW>
            gm(end+1,1)=-(md(j)+t*(md(j+1)-md(j))); %#ok<AGROW>
        end
    end
end
a=struct('gainCross_Hz',gc,'phaseMargin_deg',pm,'phaseCross_Hz',pc,'gainMargin_dB',gm, ...
    'band_Hz',[f(1),f(end)],'magnitude_dB',md,'phase_deg',ph);
end
