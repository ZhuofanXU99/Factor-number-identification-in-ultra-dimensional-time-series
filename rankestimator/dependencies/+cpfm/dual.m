function [B,info] = dual(A,floorValue)
%DUAL B=A(A'*A)^(-1); optional eigenvalue floor from Remark 8.
G=(A.'*A); G=(G+G.')/2; r=size(A,2);
if r==0, B=A; info=struct('minEigenvalue',NaN,'nFloored',0,'dualResidual',0); return; end
[V,L]=eig(G); z=real(diag(L));
if floorValue==0
    assert(min(z)>1e-12*max(1,max(z)),'cpfm:SingularGram', ...
        'Singular or nearly singular mode Gram; use explicit regularization.');
end
zz=max(z,floorValue); B=A*(V*diag(1./zz)*V.');
info=struct('minEigenvalue',min(z),'nFloored',sum(z<floorValue), ...
    'dualResidual',norm(A.'*B-eye(r),'fro'));
end
