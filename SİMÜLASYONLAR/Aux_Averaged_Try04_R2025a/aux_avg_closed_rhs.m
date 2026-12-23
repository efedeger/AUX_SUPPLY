function [dx,y,q]=aux_avg_closed_rhs(z,w,p)
% Compatibility entry point; Try04 state/input/output vectors have changed.
[dx,y,q]=aux_avg_rhs(z,w,p);
end
