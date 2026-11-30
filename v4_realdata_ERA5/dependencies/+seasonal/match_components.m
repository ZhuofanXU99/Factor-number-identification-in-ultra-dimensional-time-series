function out=match_components(A,B)
r=size(A{1},2);s=size(B{1},2);S=ones(r,s);Ga=ones(r);Gb=ones(s);for k=1:3,S=S.*(A{k}'*B{k});Ga=Ga.*(A{k}'*A{k});Gb=Gb.*(B{k}'*B{k});end
S=S./sqrt(diag(Ga)*diag(Gb)');out=struct('similarity',abs(S),'pairs',zeros(0,3),'unmatched_a',1:r,'unmatched_b',1:s,'cos_principal_angles',[],'principal_angles_degrees',[],'rank_a',r,'rank_b',s,'numerical_subspace_dimensions',[0 0],'matching_rule','global max sum(similarity-0.5), optional unmatched; 0.5 descriptive only');
if r==0||s==0,return;end
% Hungarian minimization with explicit dummy partners; no toolbox dependency.
n=r+s;gain=zeros(n);gain(1:r,1:s)=abs(S)-.5;C=max(gain(:))-gain;assignment=hungarian(C);
for i=1:r,j=assignment(i);if j<=s&&abs(S(i,j))>.5,out.pairs(end+1,:)=[i j abs(S(i,j))];end,end
out.unmatched_a=setdiff(1:r,out.pairs(:,1));out.unmatched_b=setdiff(1:s,out.pairs(:,2));
[Ua,Da]=eig((Ga+Ga')/2);la=diag(Da);ka=la>max(la)*1e-10;[Ub,Db]=eig((Gb+Gb')/2);lb=diag(Db);kb=lb>max(lb)*1e-10;
Craw=ones(r,s);for k=1:3,Craw=Craw.*(A{k}'*B{k});end
M=diag(1./sqrt(la(ka)))*Ua(:,ka)'*Craw*Ub(:,kb)*diag(1./sqrt(lb(kb)));sv=min(1,max(0,svd(M)));out.cos_principal_angles=sv;out.principal_angles_degrees=acosd(sv);out.numerical_subspace_dimensions=[sum(ka) sum(kb)];
end
function assignment=hungarian(C)
n=size(C,1);u=zeros(n+1,1);v=u;p=zeros(n+1,1);way=p;
for i=1:n
 p(1)=i;j0=1;minv=inf(n+1,1);used=false(n+1,1);
 while true
  used(j0)=true;i0=p(j0);delta=Inf;j1=0;
  for j=2:n+1
   if ~used(j),cur=C(i0,j-1)-u(i0+1)-v(j);if cur<minv(j),minv(j)=cur;way(j)=j0;end;if minv(j)<delta,delta=minv(j);j1=j;end;end
  end
  for j=1:n+1,if used(j),u(p(j)+1)=u(p(j)+1)+delta;v(j)=v(j)-delta;else,minv(j)=minv(j)-delta;end,end
  j0=j1;if p(j0)==0,break;end
 end
 while true,j1=way(j0);p(j0)=p(j1);j0=j1;if j0==1,break;end,end
end
assignment=zeros(n,1);for j=2:n+1,assignment(p(j))=j-1;end
end
