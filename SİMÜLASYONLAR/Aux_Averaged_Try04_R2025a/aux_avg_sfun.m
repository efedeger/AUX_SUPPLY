function aux_avg_sfun(block)
% Level-2 MATLAB S-function: continuous nonlinear closed-loop DCM model.
setup(block);
end
function setup(b)
b.NumDialogPrms=2; b.DialogPrmsTunable={'Nontunable','Nontunable'};
b.NumInputPorts=1;b.NumOutputPorts=1;
b.SetPreCompInpPortInfoToDynamic;b.SetPreCompOutPortInfoToDynamic;
b.InputPort(1).Dimensions=5;b.InputPort(1).DatatypeID=0;
b.InputPort(1).Complexity='Real';b.InputPort(1).DirectFeedthrough=true;
b.OutputPort(1).Dimensions=15;b.OutputPort(1).DatatypeID=0;
b.OutputPort(1).Complexity='Real';
b.NumContStates=numel(b.DialogPrm(2).Data);b.SampleTimes=[0 0];b.SimStateCompliance='DefaultSimState';
b.RegBlockMethod('InitializeConditions',@init);
b.RegBlockMethod('Derivatives',@derivatives);
b.RegBlockMethod('Outputs',@outputs);
end
function init(b)
b.ContStates.Data=b.DialogPrm(2).Data;
end
function derivatives(b)
p=b.DialogPrm(1).Data;z=b.ContStates.Data;w=b.InputPort(1).Data;
[dx,~,q]=aux_avg_closed_rhs(z,w,p);
assert(q.valid,'Outside active unsaturated DCM region.');
b.Derivatives.Data=dx;
end
function outputs(b)
p=b.DialogPrm(1).Data;z=b.ContStates.Data;w=b.InputPort(1).Data;
[~,y]=aux_avg_closed_rhs(z,w,p);b.OutputPort(1).Data=y;
end
