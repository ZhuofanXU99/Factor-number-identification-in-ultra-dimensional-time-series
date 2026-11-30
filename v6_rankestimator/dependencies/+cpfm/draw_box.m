function draw_box(ax,x,y,width,color)
%DRAW_BOX Toolbox-free Tukey 1.5 IQR whiskers and linear empirical quartiles.
y=y(isfinite(y)); if isempty(y), return; end
q=cpfm.quantiles(y,[0.25 0.5 0.75]); iq=q(3)-q(1);
wh=[min(y(y>=q(1)-1.5*iq)),max(y(y<=q(3)+1.5*iq))];
patch(ax,x+width*[-1 1 1 -1]/2,[q(1) q(1) q(3) q(3)],color,'EdgeColor',color);
plot(ax,x+width*[-1 1]/2,[q(2) q(2)],'-','Color',[0.1 0.1 0.1],'LineWidth',1);
plot(ax,[x x],[wh(1) q(1)],'-','Color',color);
plot(ax,[x x],[q(3) wh(2)],'-','Color',color);
for t=wh, plot(ax,x+width*[-1 1]/3,[t t],'-','Color',color); end
out=y(y<wh(1) | y>wh(2)); plot(ax,repmat(x,size(out)),out,'.','Color',color,'MarkerSize',3);
end
