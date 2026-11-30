function [up,lo]=edge(G)
[z,~]=eig((G+G')/2);z=sort(real(diag(z)),'descend');up=z(1);lo=-z(end);
end
