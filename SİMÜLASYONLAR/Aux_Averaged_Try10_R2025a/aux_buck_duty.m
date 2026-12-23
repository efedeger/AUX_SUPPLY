function d=aux_buck_duty(vin,vo,il,vcomp,p)
% Peak-current averaged modulator consistent with PLECS ramp convention.
% VsenseOffset+Ksense*(iL+deltaIon/2)+Islope*d = Vcomp.
% DeltaIon approximated with frozen on-slope and average inductor current.
m1=(vin-vo-(p.Rhi+p.RLb).*il)./p.Lb;
d=(vcomp-p.VsenseOffset-p.Ksense*il)./(p.Islope+p.Ksense*m1/(2*p.fsB));
d=min(max(d,p.dminB),p.dmaxB);
end
