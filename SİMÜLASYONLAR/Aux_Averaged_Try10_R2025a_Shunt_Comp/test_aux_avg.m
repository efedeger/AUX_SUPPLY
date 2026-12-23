function test_aux_avg()
% Run a headless regression of the supplied parameters without saving figures.
p=aux_avg_params();p.showFigures=false;p.saveFigures=false;
r=run_aux_avg(p);
assert(isequal(size(r.Gd),[5 3]));
assert(numel(r.oldOperatingPoint.x)==23 && numel(r.op.x)==24);
assert(abs(r.network.zero_Hz-31.83099)<.001 && abs(r.network.pole_Hz-755.26255)<.001);
assert(r.single.stable && r.typeII.stable);
assert(abs(r.single.margins.gainCross_Hz(1)-129.87)<1);
assert(abs(r.typeII.margins.gainCross_Hz(1)-481.64)<2);
assert(abs(r.change100Hz_dB+14.707)<.1);
s=2i*pi*r.network.peakLead_Hz;
assert(abs(angle(evalfr(r.network.typeIIZ,s)/evalfr(r.network.oldZ,s))*180/pi-r.network.peakLead_deg)<1e-6);
fprintf('Passed: Try10 duty and TL431 comparison.\n');
end
