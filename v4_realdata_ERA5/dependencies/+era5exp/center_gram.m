function Qc=center_gram(Q)
%CENTER_GRAM Exact C_n Q C_n without constructing a dense projection product.
a=mean(Q,1); Qc=Q-a-a'+mean(a); Qc=(Qc+Qc')/2;
end
