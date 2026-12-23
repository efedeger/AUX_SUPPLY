% Compare original Try04 and a nominal series COMP RC candidate.
% Edit these three candidate values to investigate alternatives.
p_original=aux_avg_params;
p_candidate=p_original;
p_candidate.Rcomp=220;   % ohms, SERIES with C8 (NOT TL431 Rz)
p_candidate.C8=10e-6;    % farads
p_candidate.C7=10e-6;    % farads; TL431 remains unchanged
baseDir=fileparts(mfilename('fullpath'));
r_original=analyze_aux_avg(p_original,fullfile(baseDir,'analysis_original'));
r_candidate=analyze_aux_avg(p_candidate,fullfile(baseDir,'analysis_comp_rc'));
compare_aux_compensation(p_original,p_candidate);
if p_candidate.Rcomp>0
    fprintf('COMP RC zero: %.3f Hz\n',1/(2*pi*p_candidate.Rcomp*p_candidate.C8));
end
