function Z = project_mode(D,B,i,k)
%PROJECT_MODE Equation (13), all times together; return dk-by-T.
D=cpfm.prepare(D); others=[1:k-1,k+1:D.K];
C=cell(1,numel(others));
for j=1:numel(others), C{j}=B{others(j)}(:,i); end
v=cpfm.basis(C);
Z=reshape(v.'*D.mode{k},D.dims(k),D.T);
end
