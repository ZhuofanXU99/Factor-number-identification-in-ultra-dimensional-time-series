function des=design(time,reference)
t=hours(time-time(1));
if nargin<2,reference=struct('origin',time(1),'center',mean(t),'scale',max(abs(t-mean(t))));end
u=(hours(time-reference.origin)-reference.center)/reference.scale;h=hour(time);
D=[ones(numel(time),1) u cos(2*pi*h/24) sin(2*pi*h/24) cos(4*pi*h/24) sin(4*pi*h/24)];[Q,R]=qr(D,0);
des=struct('D',D,'Q',Q,'R',R,'p',6,'n',numel(time),'reference',reference,'columns',{{'intercept','actual_time_linear','cos24','sin24','cos12','sin12'}});
end
