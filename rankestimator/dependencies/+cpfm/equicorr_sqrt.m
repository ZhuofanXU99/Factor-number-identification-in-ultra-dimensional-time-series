function L = equicorr_sqrt(d,psi)
%EQUICORR_SQRT Symmetric PSD square root of (1-psi)I+psi*11'.
assert(psi>=-1/(d-1) && psi<=1,'cpfm:Noise','Invalid equicorrelation.');
a=sqrt(max(0,1-psi)); b=sqrt(max(0,1+(d-1)*psi));
L=a*eye(d)+(b-a)*ones(d)/d;
end
