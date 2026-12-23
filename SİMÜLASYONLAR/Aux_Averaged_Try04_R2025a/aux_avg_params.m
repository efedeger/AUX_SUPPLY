function p=aux_avg_params()
% Try04 isolated-feedback PLECS source. All quantities in SI.
p.Vin=325; p.Vref=5; p.fs=65e3; p.Lm=3.265e-3;
p.Np=97; p.Ns=[5;19;15];
p.Rpri=2.66; p.Rsense=3; p.Rmos=1e-3;
p.Rsec=[7.6e-3;130e-3;410e-3];p.Vf=.7*ones(3,1);p.Rd=1e-3*ones(3,1);
p.C=[1000e-6;100e-6;47e-6;220e-6];
p.ESR=[13e-3;74e-3;350e-3;50e-3];p.Lf=4.7e-6;p.RLf=0;
% CPL, CRL and CCL can coexist in parallel. Try04 uses only CPL.
p.Pcpl=[4.22;2.22;.316];p.Vmin=[4;16;10];p.tauLoad=1e-5*ones(3,1);
p.Gload=zeros(3,1);p.Iload=zeros(3,1);
% TL431 mask and surrounding circuit
p.R14=2.5e3;p.R16=2.5e3;p.R17=120;p.R12=1e3;
p.Atl=750;p.ftl=2.5e3;p.VtlMax=5;p.VkaOffset=2.5;
% Compensation: series Rz+C7 in parallel with C5. Try04 has only C7.
p.C7=10e-6;p.Rz=0;p.C5=0;
% Optocoupler mask
p.CTR=1.25;p.Vled=1.2;p.VceSat=.3;p.Cvce=10e-12;
% UC3844-like behavioral block: ideal constant source (no compliance).
% Rcomp is the SERIES resistor of the COMP-to-GND C8 branch; 0 = Try04.
p.Isource=1e-3;p.C8=1e-6;p.Rcomp=0;p.VcompOffset=1.4;p.compGain=1/3;
p.VcsMax=1;p.dmin=0;p.dmax=.48;
p.fmin=1;p.fmax=p.fs/10;p.nfreq=1200;p.showFigures=true;
end
