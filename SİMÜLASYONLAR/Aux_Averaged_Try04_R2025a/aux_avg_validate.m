function aux_avg_validate(p)
assert(all(p.Pcpl>=0)&&all(p.Gload>=0)&&all(p.Iload>=0),'Load settings must be nonnegative.');
assert(all(p.C>0)&&all(p.ESR>=0)&&all(p.Vmin>0)&&all(p.tauLoad>0));
assert(all(p.Rsec+p.Rd>0)&&p.Lm>0&&p.Lf>0&&p.fs>0&&p.Vin>0);
assert(all([p.R14 p.R16 p.R17 p.R12 p.Atl p.ftl p.VtlMax p.CTR p.VceSat p.C7 p.compGain p.Isource p.Rsense p.VcsMax]>0));
assert(p.C5>=0&&p.Rz>=0&&p.C8>=0&&p.Cvce>=0&&p.C8+p.Cvce>0);
assert(isscalar(p.Rcomp)&&isfinite(p.Rcomp)&&p.Rcomp>=0,'Rcomp must be nonnegative.');
if p.Rcomp>0
    assert(p.C8>0&&p.Cvce>0,'Series COMP RC requires positive C8 and Cce.');
end
assert(p.dmin>=0&&p.dmax>p.dmin&&p.dmax<1);
end
