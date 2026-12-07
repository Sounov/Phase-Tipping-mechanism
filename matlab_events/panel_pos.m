function p = panel_pos(k)
%PANEL_POS  Position of panel k (1..4) in a 2x2 grid, with room above each
%   row for the title and below it for the x-label.
w = 0.395;  h = 0.330;  gapx = 0.105;
colx = [0.085 0.085+w+gapx];
rowy = [0.600 0.105];
r = ceil(k/2);  c = 2 - mod(k,2);
p = [colx(c) rowy(r) w h];
end
