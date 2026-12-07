function panel_frame(ax, M, ttl, three, CI, CS)
%PANEL_FRAME  Common furniture for a time-series panel.
if three
    plot([0 100], M.b*[1 1], 'Color', CI, 'LineWidth', 1.3)
end
ylim([-0.05 1.55]); ylabel('r')
title(ttl, 'FontSize', 9)
text(0.12, M.c1(2)+0.05, '\Sigma(t)', 'FontSize', 8, 'Color', CS)
set(ax, 'TickDir','in', 'LineWidth', 0.7, 'Layer','top')
end
