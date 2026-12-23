function t=aux_avg_metrics(m,p)
% Full averaged-model margins (may lie outside trustworthy frequency band).
[gm,pm,wgm,wpm]=margin(m.L); mm=allmargin(m.L);
t=struct('GM_dB',20*log10(gm),'PM_deg',pm,'fc_Hz',wpm/(2*pi), ...
 'fgm_Hz',wgm/(2*pi),'stable',m.stable,'allMargins',mm,'validBand_Hz',p.fs/10);
t.outsideBand=any(mm.PMFrequency/(2*pi)>p.fs/10)||any(mm.GMFrequency/(2*pi)>p.fs/10);
t.openRHP=sum(real(m.openPoles)>1e-7);
t.openMarginal=sum(abs(real(m.openPoles))<=1e-7);
% A negative GM may be a lower stability boundary, not a gain-increase margin.
% With open RHP poles the direct closed-state poles and Nyquist criterion matter.
% Do not interpret absent gain/phase crossing as a certified stability margin.
end
