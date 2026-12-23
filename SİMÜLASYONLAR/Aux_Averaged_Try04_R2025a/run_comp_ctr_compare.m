clear; clc; close all;

outdir = fullfile(pwd,'analysis_ctr_compare');

if ~exist(outdir,'dir')
    mkdir(outdir);
end

R = [220 150 100];
C = [10 15 22]*1e-6;

CTR_values = [0.5 1.25 6];
f = logspace(0,4,2000);

for ctr = CTR_values

    fig = figure('Name',sprintf('CTR = %.2f',ctr), ...
    'Color','w');
    tiledlayout(2,1);

    ax1 = nexttile;
    hold(ax1,'on');

    ax2 = nexttile;
    hold(ax2,'on');

    for k = 1:3

        p = aux_avg_params;
        p.Rcomp = R(k);
        p.C8 = C(k);
        p.CTR = ctr;

        op = aux_avg_operating_point(p);
        m = aux_avg_linearize(p,op);

        H = squeeze(freqresp(m.L,2*pi*f));

        label = sprintf('%g ohm / %g uF', ...
            R(k),C(k)*1e6);

        semilogx(ax1,f,20*log10(abs(H)), ...
            'LineWidth',1.5,'DisplayName',label);

        semilogx(ax2,f,unwrap(angle(H))*180/pi, ...
            'LineWidth',1.5);

    end

    set([ax1 ax2],'XScale','log');
    grid(ax1,'on');
    grid(ax2,'on');

    yline(ax1,0,'--k');
    yline(ax2,-180,'--k');
    yline(ax2,180,'--k');

    xline(ax1,6500,':r','Fs/10');
    xline(ax2,6500,':r');

    title(ax1,sprintf('Loop Gain - CTR = %.2f',ctr));
    ylabel(ax1,'Magnitude (dB)');
    ylabel(ax2,'Phase (deg)');
    xlabel(ax2,'Frequency (Hz)');

    legend(ax1,'Location','best');

ax1.Toolbar.Visible = 'off';
ax2.Toolbar.Visible = 'off';

drawnow;

fname = sprintf('CTR_%g',ctr);
fname = strrep(fname,'.','p');

exportgraphics(fig, ...
    fullfile(outdir,[fname '.png']), ...
    'Resolution',180);

savefig(fig,fullfile(outdir,[fname '.fig']));

end