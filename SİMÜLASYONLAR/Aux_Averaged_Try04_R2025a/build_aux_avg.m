function mdl=build_aux_avg(p)
% Optional Simulink builder: nonlinear continuous averaged model, initialized
% at steady state. Does not open or alter any PLECS/old Simulink files.
if nargin<1||isempty(p),p=aux_avg_params;end
op=aux_avg_operating_point(p);
z0=op.x;
mdl='aux_averaged_generated'; 
if bdIsLoaded(mdl)||exist([mdl '.slx'],'file')
    mdl=['aux_averaged_' datestr(now,'yyyymmdd_HHMMSS')];
end
assert(~bdIsLoaded(mdl)&&~exist([mdl '.slx'],'file'),'Generated model name already exists.');
new_system(mdl);
mw=get_param(mdl,'ModelWorkspace');assignin(mw,'p',p);assignin(mw,'z0',z0);
assignin(mw,'loadDelta',zeros(3,1));assignin(mw,'Vin0',p.Vin);assignin(mw,'Vref0',p.Vref);
set_param(mdl,'Solver','ode15s','StopTime','0.05','RelTol','1e-7','AbsTol','1e-9','MaxStep','1e-5');
% Source at operating point; slight 0.01% reference step at 10 ms.
add_block('simulink/Sources/Step',[mdl '/Vin'], 'Time','0.01','Before','Vin0','After','Vin0','Position',[40 45 100 75]);
add_block('simulink/Sources/Step',[mdl '/Reference'],'Time','0.01','Before','Vref0','After','1.0001*Vref0','Position',[40 105 100 135]);
add_block('simulink/Sources/Constant',[mdl '/Load_current_disturbance'],'Value','loadDelta','Position',[40 165 100 195]);
add_block('simulink/Signal Routing/Mux',[mdl '/Inputs'],'Inputs','3','Position',[150 40 155 195]);
add_block('simulink/User-Defined Functions/Level-2 MATLAB S-Function',[mdl '/DCM averaged isolated flyback'], ...
  'FunctionName','aux_avg_sfun','Parameters','p,z0','Position',[220 75 420 150]);
add_block('simulink/Signal Routing/Demux',[mdl '/Outputs'],'Outputs','15','Position',[475 30 480 510]);
names={'V5','V20','Vaux','V5pre','Vcs','Vcomp','Iled','Ik','Ic','Ipk','Duty','IdleDuty','Iload5','Iload20','IloadAux'};
for j=1:15
    add_block('simulink/Sinks/Out1',[mdl '/' names{j}],'Position',[555 25+30*j 585 39+30*j]);
    add_line(mdl,['Outputs/' num2str(j)],[names{j} '/1'],'autorouting','on');
end
add_block('simulink/Sinks/Scope',[mdl '/All_outputs'],'Position',[480 530 530 560]);
add_line(mdl,'Vin/1','Inputs/1','autorouting','on');add_line(mdl,'Reference/1','Inputs/2','autorouting','on');
add_line(mdl,'Load_current_disturbance/1','Inputs/3','autorouting','on');
add_line(mdl,'Inputs/1','DCM averaged isolated flyback/1','autorouting','on');
add_line(mdl,'DCM averaged isolated flyback/1','Outputs/1','autorouting','on');
add_line(mdl,'DCM averaged isolated flyback/1','All_outputs/1','autorouting','on');
set_param(mdl,'SimulationCommand','update');
save_system(mdl,fullfile(pwd,[mdl '.slx']));open_system(mdl);
end
