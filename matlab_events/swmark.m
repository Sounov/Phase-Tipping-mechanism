function swmark(t, lab, y, CK, side)
%SWMARK  Dotted vertical line marking a change of the input.
%   side = 'r' (default) puts the label to the right of the line, 'l' to the
%   left -- useful when something else occupies the space on the right.
if nargin < 5, side = 'r'; end
plot([t t], [-0.05 1.55], ':', 'Color', CK, 'LineWidth', 0.7)
if strcmp(side,'l')
    text(t-0.07, y, lab, 'FontSize', 7.2, 'Color', CK, ...
         'VerticalAlignment','top', 'HorizontalAlignment','right')
else
    text(t+0.07, y, lab, 'FontSize', 7.2, 'Color', CK, ...
         'VerticalAlignment','top')
end
end
