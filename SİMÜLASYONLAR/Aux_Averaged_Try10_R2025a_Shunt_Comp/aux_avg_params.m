function p=aux_avg_params()
% Aux_Supply_Try10_Fine_Tuning.plecs (SI). Edit here; run run_aux_avg.
p.Vin=325;
p.CTR=1.25;               % change to 0.5 or 6 for another fixed operating point
p.Cold=10e-6;              % previous TL431: direct K-REF capacitor
p.singleCap=false;         % selected internally by run_aux_avg for each case
p.P=[2;2;2;.316];          % [5V,3.3V,15V,Aux] maximum powers W
p.ref=[2.5;.8;.8];         % actual feedback reference voltages
p.tauLoad=10e-6; p.VminLoad=2;
% Flyback_1
p.fsF=65e3; p.Lm=3.265e-3; p.Np=97; p.Ns=[5;19;15];
p.Rpri=2.66; p.Rsense=3; p.Rmos=.001;
p.Rsec=[.0076;.130;.410]; p.Vf=.7; p.Rd=.001;
p.dminF=0; p.dmaxF=.48; p.VcsMax=1; p.VcompOffset=1.4; p.compGain=1/3;
p.Crect=[1000e-6;100e-6;47e-6]; p.ESRrect=[.013;.074;.350];
p.Lf=4.7e-6; p.RLf=0; p.Cpost=220e-6; p.ESRpost=.050;
% Flyback TL431 / optocoupler
p.R18=2500; p.R19=2500; p.R20=120; p.R21=1000;
p.R1=10e3; p.C9=.5e-6; p.C1=22e-9; % final Type II, Flyback_1
p.R22=220; p.C10=10e-6; p.Cvce=10e-12;
p.Atl=750; p.ftl=2500; p.VtlMax=5; p.VkaOffset=2.5;
p.Vled=1.2; p.VceSat=.3; p.Isource=.001;
% AP64102_2 (3.3V) and AP64102_3 (15V)
p.fsB=500e3; p.Lb=[15e-6;33e-6]; p.Cout=[22e-6;22e-6];
p.ESRout=[.010;.010]; p.Cin=[22e-6;22e-6]; % top C3/C4, ideal
p.Rhi=[.150;.150]; p.Rlo=[.080;.080]; p.RLb=[0;0];
p.RfbTop=[3125;17750]; p.RfbBot=[1000;1000];
p.RenTop=[24000;134000]; p.RenBot=[10000;10000];
p.ENon=1.18; p.ENoff=1.09;
p.ISS=4e-6; p.CSS=10e-9; p.VSSclamp=1; p.Rreset=100;
p.gm=.0015; p.Rbz=37e3; p.Cbz=2.7e-9; p.Cbp=.6e-12;
p.VbClamp=4; p.RbClamp=100; p.Ksense=.089; p.VsenseOffset=.25;
p.Islope=3.74; p.dminB=.01; p.dmaxB=.95;
% Plots. No extra sweeps or reports.
p.fmin=1; p.fmax=p.fsF/10; p.nfreq=1800;
p.showFigures=true; p.saveFigures=true;
p.compareTL431=true; % false: display just duty to Vout
end
