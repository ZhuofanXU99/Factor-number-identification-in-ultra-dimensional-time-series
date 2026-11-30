function des=design(n)
t=(0:n-1)';u=(t-mean(t))/max(abs(t-mean(t)));D=[ones(n,1) u cos(2*pi*t/24) sin(2*pi*t/24) cos(4*pi*t/24) sin(4*pi*t/24)];
[Q,R]=qr(D,0);assert(rank(D)==6);assert(norm(Q'*Q-eye(6),'fro')<1e-12);
des=struct('D',D,'Q',Q,'R',R,'p',6,'n',n,'columns',{{'intercept','scaled_linear','cos24','sin24','cos12','sin12'}},'cond',cond(R));
end
